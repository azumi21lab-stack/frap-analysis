#!/usr/bin/env python3
"""Find measurement folders and make an input CSV for 01_run_frap.py.
Uses only the Python standard library. TIFF pixels are never read or modified.
"""
from pathlib import Path
import argparse
import csv
import os
import re
import sys
import tempfile

COLUMNS = ['mass', 'condition', 'diameter_px', 'N', 'repeat', 'path']
MEASUREMENT = re.compile(r'_(\d+)pix_N(\d+)_(\d+)(?:_LSM)?$', re.IGNORECASE)
MASS = re.compile(r'(?<![A-Za-z0-9])(\d+(?:\.\d+)?)\s*kDa(?![A-Za-z0-9])', re.IGNORECASE)
CONDITION = re.compile(r'(?<![A-Za-z0-9])((?:M\d+)?C\d+(?:\.\d+)?)(?![A-Za-z0-9])', re.IGNORECASE)


def measurement_folders(root):
    """Search recursively, treating each .tif.frames folder as one measurement."""
    root = root.expanduser().resolve()
    if not root.is_dir():
        raise ValueError('Parent folder not found: ' + str(root))
    if root.name.endswith('.tif.frames'):
        return [root]
    found = []

    def on_error(error):
        raise error

    for parent, directories, _ in os.walk(root, followlinks=False, onerror=on_error):
        keep = []
        for name in sorted(directories):
            if name.startswith('.'):
                continue
            folder = Path(parent) / name
            if folder.is_symlink():
                continue
            if name.endswith('.tif.frames'):
                found.append(folder.resolve())
            else:
                keep.append(name)
        directories[:] = keep
    return found


def nearest_label(folder, pattern, normalize):
    """Use the measurement name first, then the nearest informative ancestor."""
    name = folder.name.removesuffix('.tif.frames')
    for component in [name] + [p.name for p in folder.parents]:
        labels = sorted({normalize(m.group(1)) for m in pattern.finditer(component)})
        if len(labels) > 1:
            raise ValueError('Multiple labels in one folder name: ' + component)
        if labels:
            return labels[0]
    return None


def parse_measurement(folder, mass=None, condition=None):
    name = folder.name.removesuffix('.tif.frames')
    match = MEASUREMENT.search(name)
    if not match:
        raise ValueError('Name must end with _26pix_N1_0001_LSM (numbers may vary)')
    diameter, n_group, repeat = map(int, match.groups())
    if min(diameter, n_group, repeat) <= 0:
        raise ValueError('Diameter, N and repeat must be positive integers')
    detected_mass = nearest_label(folder, MASS, lambda s: s + 'kDa')
    if detected_mass and detected_mass not in ['20kDa', '500kDa']:
        raise ValueError('Only 20kDa and 500kDa are supported: ' + detected_mass)
    if mass and detected_mass and mass != detected_mass:
        raise ValueError('--mass conflicts with the folder name: ' + detected_mass)
    selected_mass = detected_mass or mass
    if not selected_mass:
        raise ValueError('Mass not found; use a 20kDa/500kDa parent folder or --mass')
    detected_condition = nearest_label(folder, CONDITION, str.upper)
    if condition and detected_condition and condition.upper() != detected_condition:
        raise ValueError('--condition conflicts with the folder name: ' + detected_condition)
    selected_condition = detected_condition or condition
    if not selected_condition:
        raise ValueError('Condition not found; include M2C1/C1 in a name or use --condition')
    if Path(selected_condition).name != selected_condition or selected_condition in ['.', '..']:
        raise ValueError('Condition must be a simple label, not a path')
    metadata = folder / (name + '.txt')
    if not metadata.is_file():
        raise ValueError('Matching metadata TXT not found: ' + metadata.name)
    frame_pattern = re.compile(re.escape(name) + r'_C001T(\d+)\.tif$', re.IGNORECASE)
    frame_one = False
    for filename in os.listdir(folder):
        if filename.startswith('.'):
            continue
        frame = frame_pattern.fullmatch(filename)
        if frame and int(frame.group(1)) == 1:
            frame_one = True
            break
    if not frame_one:
        raise ValueError('Matching first TIFF frame (C001T001.tif) not found')
    return dict(mass=selected_mass, condition=selected_condition, diameter_px=diameter,
                N=n_group, repeat=repeat, path=str(folder))


def write_input_csv(output, rows, overwrite=False):
    output = output.expanduser().resolve()
    if output.suffix.lower() != '.csv':
        raise ValueError('--output must end with .csv')
    if output.exists() and not overwrite:
        raise ValueError('CSV already exists; choose another --output or add --overwrite')
    for row in rows:
        raw = Path(row['path'])
        if raw in output.parents:
            raise ValueError('Save the CSV outside measurement folders')
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile('w', encoding='utf-8-sig', newline='',
                                         dir=output.parent, suffix='.tmp', delete=False) as f:
            temporary = Path(f.name)
            writer = csv.DictWriter(f, fieldnames=COLUMNS)
            writer.writeheader()
            writer.writerows(rows)
        temporary.replace(output)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    return output


def main():
    parser = argparse.ArgumentParser(description='Parent TIFF folders -> input CSV. No fitting or TIFF modification.')
    parser.add_argument('--root', type=Path, action='append', required=True,
                        help='Parent folder to scan recursively; repeat for multiple locations')
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent / 'input_auto.csv',
                        help='Generated CSV; default: input_auto.csv next to this script')
    parser.add_argument('--mass', choices=['20kDa', '500kDa'],
                        help='Explicit mass for a single-mass collection when names contain no mass')
    parser.add_argument('--condition', help='Explicit condition when names contain no condition')
    parser.add_argument('--overwrite', action='store_true', help='Explicitly replace an existing output CSV')
    args = parser.parse_args()
    folders = set()
    problems = []
    for root in args.root:
        try:
            folders.update(measurement_folders(root))
        except (OSError, ValueError) as error:
            problems.append(str(error))
    if not folders and not problems:
        problems.append('No measurement folders ending in .tif.frames were found')
    rows, names = [], {}
    for folder in sorted(folders):
        try:
            row = parse_measurement(folder, args.mass, args.condition)
            key = (row['mass'], folder.name.removesuffix('.tif.frames'))
            if key in names:
                raise ValueError('Duplicate measurement name within mass; also found at ' + str(names[key]))
            names[key] = folder
            rows.append(row)
        except (OSError, ValueError) as error:
            problems.append(str(folder) + ': ' + str(error))
    if problems:
        parser.exit(2, 'CSV was not written. Check the following folders/settings:\n' +
                    '\n'.join('- ' + p for p in problems) + '\n')
    rows.sort(key=lambda r: (r['mass'], r['condition'], r['diameter_px'], r['N'], r['repeat'], r['path']))
    try:
        output = write_input_csv(args.output, rows, args.overwrite)
    except (OSError, ValueError) as error:
        parser.exit(2, 'CSV was not written: ' + str(error) + '\n')
    print(f'Saved {len(rows)} measurements to {output}')
    for mass in ['20kDa', '500kDa']:
        print(f'  {mass}: {sum(r["mass"] == mass for r in rows)}')
    print('Review the CSV, then run: python3 01_run_frap.py --input "' + str(output) + '" --check')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
