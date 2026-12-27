# FRAP画像解析：生TIFFから半径・回復曲線・KWWフィットまで

操作は **`00_make_input_csv.py`で入力一覧を作る → `01_run_frap.py`で解析する** の2段階です。`02_frap_functions.py`は解析時に自動で読み込まれるため，単独では実行しません。

20 kDa・500 kDaで同じ計算を使います。分子量は入力CSVのラベルで指定します。公開用ファイルはすべて同じ階層に置き，生画像・解析結果は公開用ソースとは分けます。

計算内容を数式で確認したい場合は，**[解析処理と数式の説明（README_METHODS.md）](README_METHODS.md)** を参照してください。前処理，2種類のROI，KWWフィット，半回復時間，出力される診断値を処理順に説明しています。

## ファイル

|ファイル|役割|
|---|---|
|`00_make_input_csv.py`|親フォルダを再帰探索して入力CSVを自動作成|
|`01_run_frap.py`|入力確認，TIFF読み込み，解析実行，結果保存|
|`02_frap_functions.py`|ガウス近似とKWWの数値計算。単独で実行しない|
|`input.csv`|手動で記入する場合の例。自動生成版はinput_auto.csv|
|`requirements.txt`|必要なPythonライブラリ|
|`README.md`|入力の準備・実行・出力の使い方|
|[README_METHODS.md](README_METHODS.md)|処理の目的・数式・コードとの対応|
|`.gitignore`|生画像・結果・仮想環境をGitの対象外にする設定|

**この8ファイルを同じ場所に置けば使えます。追加のコードフォルダや入力JSONは不要です。** 同梱のinput.csvは架空の記入例で，生TIFFは含みません。

## 1．入力データを用意する

1測定につき，連番のTIFFと装置メタデータTXTを1フォルダに入れます。フォルダ名とファイル名は次のように一致させてください。

```text
sample_M2C1_20kDa_26pix_N1_0001_LSM.tif.frames/
  sample_M2C1_20kDa_26pix_N1_0001_LSM.txt
  sample_M2C1_20kDa_26pix_N1_0001_LSM_C001T001.tif
  sample_M2C1_20kDa_26pix_N1_0001_LSM_C001T002.tif
  ...
  sample_M2C1_20kDa_26pix_N1_0001_LSM_C001T750.tif
```

- 入力は**1ファイル1フレームの256×256画素画像**です。多ページTIFFの時系列は対象外です。
- TXTには `T Dimension` の全枚数・開始終了時刻と，`X Dimension` の `[um/pixel]` が必要です。実際の装置書き出しTXTを一緒に残します。
- グレースケールはそのまま，RGBは緑チャンネルを使います。
- 正規の連番ファイルのみを使います。`(1)`等の複製と `._` 補助ファイルは読み飛ばしますが，削除はしません。

## 2．親フォルダから入力CSVを自動作成する

ターミナルで公開用ファイルがある場所に移動し，`--root`に生TIFFの親フォルダを指定します。日付や実験ごとに下位フォルダがあっても，`.tif.frames`フォルダまで再帰的に探します。生画像をコードの場所へ移す必要はありません。この一覧作成にはPython標準ライブラリだけを使います。

20 kDa・500 kDaが別々の場所にある場合は，`--root`を複数指定します。

```bash
python3 00_make_input_csv.py \
  --root "/path/to/20kDa/1_RawData" \
  --root "/path/to/500kDa/1_RawData" \
  --output input_auto.csv
```

両分子量が共通の親フォルダの下にあれば，その親1つで構いません。

```bash
python3 00_make_input_csv.py --root "/path/to/raw_data" --output input_auto.csv
```

上のパスは記入例です。自分の生データの場所へ置き換えてください。1つの分子量が複数のドライブ等に分かれていても，`--root`を追加できます。親子のフォルダを重ねて指定しても，同じ測定は1回だけ登録します。

### 自動で読み取る項目

|CSVの列|読み取り元|
|---|---|
|mass|測定フォルダ名の20kDa/500kDa。なければ最も近い親フォルダの同表記|
|condition|測定フォルダ名のM2C1やC1等。なければ最も近い親フォルダ|
|diameter_px|`_26pix_`の26（設定直径）|
|N|`_N1_`の1|
|repeat|`_N1_0003_LSM`の0003を反復番号3として読む|
|path|見つかった測定フォルダの絶対パス|

例えば `sample_M2C1_500kDa_26pix_N2_0003_LSM.tif.frames` は，500kDa・M2C1・直径26pixel・N2・反復3となります。末尾の `_LSM` は省略も可能です。

分子量や条件が名前にない場合は，**その親フォルダに含まれるデータが単一の分子量・条件であることを自分で確認したうえで**指定できます。

```bash
python3 00_make_input_csv.py \
  --root "/path/to/single_collection" \
  --mass 20kDa --condition C1 \
  --output input_auto.csv
```

`--mass`と`--condition`は，名前から読み取れないラベルを補う指定です。名前から読み取れる値と指定が食い違う場合は，取り違えを避けるため停止します。両分子量を一度に探索する通常の例では`--mass`は不要です。

読み取れない項目，名前の重複，対応するTXTや最初のTIFFがないフォルダがあれば，**一部だけを黙って登録せず，CSVを書き出さずに対象と理由を表示**します。フォルダ名や指定を確認して再実行してください。既存CSVはそのまま残ります。

`input_auto.csv`がすでにある場合，置き換えるには`--overwrite`を付けます。手書き例のinput.csvは自動では上書きしません。

```bash
python3 00_make_input_csv.py --root "/path/to/raw_data" --output input_auto.csv --overwrite
```

自動作成は名前・TXT・最初のフレームの存在までを確認します。続けて`01_run_frap.py --input input_auto.csv --check`でメタデータと全フレーム番号を確認します。どちらもTIFF画素を読まず，フィッティングや生画像の変更は行いません。隠しフォルダとシンボリックリンク先は再帰探索しません。

### 必要なら手動CSVも使える

Excel等で開き，**1行を1測定**として記入します。UTF-8のCSVで保存してください。

```csv
mass,condition,diameter_px,N,repeat,path
20kDa,M2C1,26,1,1,data/sample_M2C1_20kDa_26pix_N1_0001_LSM.tif.frames
500kDa,M2C1,26,1,1,data/sample_M2C1_500kDa_26pix_N1_0001_LSM.tif.frames
```

|列|記入するもの|
|---|---|
|mass|例：20kDa / 500kDa。結果を分けるラベル|
|condition|試料条件。例：C1。条件名は数値計算に使わない|
|diameter_px|設定した**直径**のpixel数。例：26。半径ではない|
|N|サンプル群の番号。例：1|
|repeat|そのN群内の測定番号。例：1|
|path|測定フォルダへのパス|

`path` は絶対パスでも，**input.csvがある場所からの相対パス**でも指定できます。別の場所にある生画像を移動・コピーする必要はありません。分子量だけでコードを変更する必要もありません。同じ分子量内で測定名が重複しないようにします。

## 3．環境を用意する

Python 3.10以上と，NumPy・SciPy・tifffileを使います。ターミナルで，ダウンロードした8ファイルのある場所に移動してください。

ライブラリが未導入なら，例えば次のように環境を作ります。

```bash
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

これはmacOS/Linuxの例です。すでに必要なライブラリがそろっていればインストールは不要です。

## 4．入力確認 → 実行

自動作成したCSVを一度開き，分子量・条件・設定直径・N・反復番号が意図したとおりか確認します。以下では`input_auto.csv`を使います。手動版を使う場合は`--input input.csv`に置き換えます。

まず，入力パス・ファイル名・TXT・フレーム番号だけを確認します。画素の読み込みやフィットは行いません。

```bash
python3 01_run_frap.py --input input_auto.csv --check
```

`Input check OK` と表示されたら，解析を実行します。

```bash
python3 01_run_frap.py --input input_auto.csv --output results/run_01
```

**既存の結果を上書きしません。** 別の解析を行う場合は，`results/run_02` のように新しい出力名に変えます。

必要なときだけ使う指定：

```bash
# 別の入力CSVを使う
python3 01_run_frap.py --input my_measurements.csv --output results/run_02

# CSVから20kDaの行だけを使う
python3 01_run_frap.py --input input_auto.csv --mass 20kDa --output results/20kDa_run_01

# 中断した同じ解析を再開する（入力・コード・環境が同一の場合のみ）
python3 01_run_frap.py --input input_auto.csv --output results/run_01 --resume
```

再開では処理済み記録を再利用します。フィット失敗をやり直したいときや条件を変えたときは，新しい出力先を使います。

## 5．出力を見る

```text
results/run_01/
  tables/
    all_measurements_fitted_1e2.csv
    all_measurements_setting.csv
    all_measurements_both_ROI.csv
    spatial_fit_summary.csv
  20kDa/
    curves/                 回復曲線・保存フィットCSV
    spatial/                差分像NPZ・半径方向プロファイルCSV
    run_info/measurements/  測定ごとの入力・処理記録
  500kDa/                   同じ構成
  run_info/
    settings.json           実行条件・入力一覧・コードの指紋
    status.json             失敗件数を含む結果のまとめ
```

最初に見る表は **`tables/all_measurements_fitted_1e2.csv`** です。

|主な列|意味|
|---|---|
|mass / condition / setting_diameter_px / N / repeat|分子量・条件・設定直径・N群・反復番号|
|radius_um / radius_squared_um2|そのROIの半径 / 半径の二乗|
|half_time_s|KWW近似曲線から求めた半回復時間（秒）|
|tau_kww_s / beta / A / B|KWWフィットのパラメータ|
|fit_status|`FIT_OK`ならフィットの計算が完了|
|fit_R2|フィットの決定係数|
|fit_window_post_s|最初のpost画像からの解析観測窓|
|half_time_in_observation|半回復時間が観測窓内かどうかの診断値|

`curves/trace_*.csv` には，各時刻のROI内平均輝度，pre規格化曲線，保存フィットを出力します。`spatial/` のCSVには同心円平均・ガウス近似・残差，NPZにはpre平均画像・post1・相対低下量を出力します。元のTIFFも残してください。NPZは全時刻の画像を保存するものではありません。

全候補を保持するため，`included=True` は最終的な採用判定ではありません。処理が終わったら `status.json` の失敗件数とCSVの `fit_status` を確認してください。

## 解析の内容

|処理|現在の設定|
|---|---|
|画像・中心|256×256，0始まりの中心座標(131,131)|
|pre平均|ブリーチ前10枚を画素ごとに平均|
|空間的な蛍光低下量|`(pre平均画像 − post1) / P0`。P0はpre10枚の**全画素平均**|
|実測半径|半径0～60pixel未満の同心円平均をガウス近似した1/e²半径|
|回復曲線|実測1/e²半径の円内と，設定直径の半分の円内を別々に平均し，**それぞれ同じ円内のpre平均**で規格化|
|解析時間|取得開始から200秒以内。最初のpost画像を時間原点にする|
|KWW|`F=A−B exp[−{t/(1.5τ_KWW)}^β]`，β自由|
|半回復時間|`t1/2=1.5τ_KWW(ln2)^(1/β)`|

半回復時間は，フィット開始値 `A−B` とプラトー `A` の中間に達する時間です。輝度そのものが0.5になる時間ではありません。

ガウス近似は振幅0～2，半径1～120pixel，オフセット−0.5～0.5で行います。KWWはA/Bが0～2，τ_KWWが0.001秒以上，βが0.1～2で，元の方法と同じ初期値・最小二乗法を使います。

**参照領域による補正，自動棄却，サイズ選別，拡散係数Dの算出，N群での平均±SD，修論用の作図は行いません。** これらのうち必要な集計・採否・作図は出力CSVを元に後段で行います。γ=1.5の物理的適用性をこのコードだけで保証するものではありません。


入力CSV自動作成の確認：再帰探索，両分子量，複数/重複する親の指定，明示ラベル，不明・矛盾・重複の検出と既存CSVの保護，解析入口の入力チェックとの互換性を確認しています。実験データの画素の読み込みや再フィットは行っていません。
