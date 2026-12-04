# bedcmmPitch
![CI](https://github.com/YASUHARA-Wataru/bedcmmPitch/actions/workflows/ci_test.yml/badge.svg)
[![PyPI version](https://badge.fury.io/py/bedcmmPitch.svg)](https://badge.fury.io/py/bedcmmPitch)
![Python Versions](https://img.shields.io/pypi/pyversions/bedcmmPitch)

**Research / Evaluation / PoC use only.**
## ピッチ検出アルゴリズム
周期性解析手法を用いたピッチ検出のアルゴリズムで、研究、PoCで用いるためのリポジトリです。
周期性解析のスコアを用いてPitchを計算するcalc_Pitch関数、
周期性解析のスコアを時系列でベイズ推定を用いてPitchを計算する、calc_Pitch_with_bayes関数、
周期性解析のスコアをViterbiという手法を用いてPitchをオフラインで計算する、calc_Pitch_with_viterbi関数、
途中の周期性解析の情報を出力するcalc_bedcmmの四つ関数を持っています。

スパイク状のノイズに対して強いピッチ検出手法です。

## Installation

### Install from PyPI

```bash
pip install bedcmmPitch
```

### Optional: Build Cython extension from source

```bash
python setup.py build_ext --inplace
```

## Example

```python
import numpy as np
from bedcmmPitch import calc_Pitch

fs = 44100
t = np.arange(fs) / fs
x = np.sin(2*np.pi*440*t)

pitch, score = calc_Pitch(x)

print(np.nanmean(pitch))
```

## スパイクノイズに対するロバスト性（pYINとの比較）

本手法を、librosa に実装されている pYIN と、スパイクノイズ環境下で比較しました。

### 結果

#### 時系列比較（スパイク比 = 1000）
![timeseries_comp](https://raw.github.com/YASUHARA-Wataru/bedcmmPitch/main/pic/spike_ratio_1000.png)

- YINはスパイクノイズ下で大きなピッチ誤差が発生する
- pYINはより安定しているが、ノイズの影響で劣化する
- bedcmmは安定した推定を維持する

#### スパイクノイズに対する検出率
![detect_ratio_comp](https://raw.github.com/YASUHARA-Wataru/bedcmmPitch/main/pic/spike_ratio_measure_ratio.png)

検出率は、推定ピッチが真値に対して±5%以内に収まるフレームの割合として定義しています。

### 実験条件
- 信号：220 Hz のサイン波
- サンプリング周波数：44.1 kHz
- スパイクノイズ：振幅比を変化させたランダムインパルス（`simulation_test.py`参照）
- ウィンドウサイズ：2048
- ホップサイズ：256

### 注意事項
- pYINはlibrosaのデフォルトパラメータを使用
- bedcmmは特に記載がない限りデフォルトパラメータを使用
- 再現用スクリプトは `simulation_test.py` に含まれています

### まとめ
bedcmmは、pYINと比較してスパイクノイズに対して有意に高いロバスト性を示します。

## bedcmmについて
パターン抽出を用いて周期性解析を行うコアアルゴリズムです。

詳細はこちら
https://github.com/YASUHARA-Wataru/bedcmm

## ライブラリについて
- numpy

ビルド時にCythonが求められます。

## 関数
- calc_Pitch
    - input(default) : datade description
        - data               : 1D array data(signal data)
        - fs(44100)          : float(sampling rate)
        - window_size(2048)  : int(window size)
        - hop_size(256)      : int(hop size)
        - fmin(65)           : float(calculation min freq)
        - fmax(2000)         : float(calculation max freq)
        - pp_mode('positive+negative'): str(perprocessing mode('positive','negative','positive+negative','threshold_diff'))
        - pp_threshold(0)   : float(perprocessing threshold(using in 'threshold_diff mode'))
        - bedcmm_smooth(3)   : int(bedcmm result smoothing size(if size 1 means do not smoothing))
        - pitch_detect_mode('peak'): str(bedcmm result peak detect mode(using in 'score','static','maximum','peak'))
        - pitch_detect_thre(0.85): float(bedcmm result peak detect threshold(using in 'score','static','peak'))
        - interpolator_mode('parabolic'): str(peak index interpolator mode('parabolic','centroid','gaussian', 'no'))
        - score_mode('lag0'): str(score normalizetion mode ('lagwise','lagwise_left','lagwise_right','lag0'))

    - output
        - Pitch data:1D array data(pitch data)
        - score data:1D array data(bedcmm score)

- calc_Pitch_with_bayes
    - input(default) : datade description
        - data               : 1D array data(signal data)
        - fs(44100)          : float(sampling rate)
        - window_size(2048)  : int(window size)
        - hop_size(256)      : int(hop size)
        - fmin(65)           : float(calculation min freq)
        - fmax(2000)         : float(calculation max freq)
        - pp_mode('positive+negative'): str(perprocessing mode('positive','negative','positive+negative','threshold_diff'))
        - pp_threshold(0)   : float(perprocessing threshold(using in 'threshold_diff mode'))
        - alpha(0.7)        : float(bayesain tracking parameter)
        - sigma(0.1)        : float(pitch conversion parameter)
        - interpolator_mode('parabolic'): str(peak index interpolator mode('parabolic','centroid','gaussian', 'no'))
        - score_mode('lag0'): str(score normalizetion mode ('lagwise','lagwise_left','lagwise_right','lag0'))

    - output
        - Pitch data:1D array data(pitch data)
        - score data:1D array data(bedcmm score)
        - prob  data:1D array data(probability)

- calc_Pitch_with_viterbi
    - input(default) : datade description
        - data               : 1D array data(signal data)
        - fs(44100)          : float(sampling rate)
        - window_size(2048)  : int(window size)
        - hop_size(256)      : int(hop size)
        - fmin(65)           : float(calculation min freq)
        - fmax(2000)         : float(calculation max freq)
        - pp_mode('positive+negative'): str(perprocessing mode('positive','negative','positive+negative','threshold_diff'))
        - pp_threshold(0)   : float(perprocessing threshold(using in 'threshold_diff mode'))
        - beta(10)          : float(Viterbi control parameter)
        - sigma(0.1)        : float(pitch conversion parameter)
        - interpolator_mode('parabolic'): str(peak index interpolator mode('parabolic','centroid','gaussian', 'no'))
        - score_mode('lag0'): str(score normalizetion mode ('lagwise','lagwise_left','lagwise_right','lag0'))

    - output
        - Pitch data:1D array data(pitch data)
        - score data:1D array data(bedcmm score)
        - prob  data:1D array data(probability)

- calc_bedcmm
    - input
        - data               : 1D array data(signal data)
        - fs(44100)          : float(sampling rate)
        - window_size(2048)  : int(window size)
        - hop_size(256)      : int(hop size)
        - fmin(None)         : float(calculation min freq)
        - fmax(None)         : float(calculation max freq)
        - pp_mode('positive'): str(perprocessing mode('positive','negative','positive+negative','threshold_diff'))
        - pp_threshold(0)   : float(perprocessing threshold(using in 'threshold_diff mode'))
        - normalize_method(lag0)  : str(score normalizetion mode ('lagwise','lagwise_left','lagwise_right','lag0'))

    - output
        - bedcmm data:2D array data(time,period)
        - norm data:1D array data(time,period)

## 計算速度
計算時間の検証スクリプトは、```speed_test.py```です。
デフォルト値でのreal_time_factorが1に近くなっており、リアルタイム処理に近くなっています。
計算時間は検証環境により少し変化します。

### Cython
preprocessing mode 'positive+negative'(default)(Accurate:Robust to noise and outliers)
```
=== Benchmark Result ===
 audio_sec  proc_sec  real_time_factor
        10    4.5790            0.4579
        20    9.4956            0.4748
        30   17.9424            0.5981
```

preprocessing mode 'positive' (Fast:Reduced computation, slightly less robust)
```
=== Benchmark Result ===
 audio_sec  proc_sec  real_time_factor
        10    2.1538            0.2154
        20    4.4243            0.2212
        30    7.9913            0.2664
```

## 注意点
基本的にデフォルトパラメータで動かしてください。
デフォルト値では、計算するピッチの範囲を65[Hz] - 2000[Hz]としました。
差異はあると思うので、興味があればパラメータを変更してみてください。
pitch_detect_threは、pitch_detect_modeがsocreの時は、入力信号の平均値と閾値の掛け算で、bedcmmの結果の閾値を作成します。また、pitch_detect_modeがstaticの時は、そのまま閾値として用います。また、peakの時は、計算している、bedcmmの最大ピーク値と閾値の掛け算となります。
pitch_detect_modeがmaxの時は、pitch_rangeを絞らないとうまく機能しません。
また、pp_modeは、デフォルトは精度が出やすく、計算が重い設定になっています。
計算を早くしたい場合は、'positive'、'negative'といったモードも使えます。
また、pp_modeのthreshold_diffは、全て正の値になるように設定しなければ、うまくscoreが機能しません。

### スコアの正規化

`score_mode`、 `normalize_method` パラメータにより、ピッチ検出スコアの
正規化方式を指定できます。

| モード | 正規化係数 |
| --- | --- |
| `lag0` | 解析フレーム全体の振幅の平均値 |
| `lagwise` | 検出ラグにおける両比較区間の振幅の平均値 |
| `lagwise_left` | 左側の比較区間の振幅の平均値 |
| `lagwise_right` | 右側の比較区間の振幅の平均値 |

**注意事項：**

- ピーク選択は正規化前の周期性解析結果に対して行います。
- `lagwise`、`lagwise_left`、`lagwise_right`では、
  ピーク補間前の正規化された周期性解析値は
  理論上0～1の範囲に収まります。
- ピーク補間により、すべてのモードで出力スコアが
  1を超える可能性があります。
  また、`lag0`では補間前でも1を超える場合があります。
- スコアは確率を表すものではありません。

## 開発者用の簡易的なインストール方法
1. フォルダ「bedcmmPitch」を作業フォルダにコピー
2. 「setup.py」を作業フォルダににコピー
3. numpy、cython、setuptools(、matplotlib(main表示用のため))がライブラリに入っている事を確認
    1. 上記ライブラリが無ければ、uvやpipで導入
4. 作業フォルダにいて、環境が動く状態でプロンプトから「python setup.py build_ext --inplace」の実行
5. main.pyの実行(動作確認)

※4.は飛ばしてもpure python実装が動きます。

## streamlitを使ったテスト

https://github.com/YASUHARA-Wataru/Periodicity_Analysis_Lab

## ライセンスについて

本リポジトリのコードは、**研究・評価・技術検証（PoC）目的に限り**利用可能です。

### 利用可能な範囲

* 研究用途での利用
* アルゴリズム評価・検証
* 技術検証（PoC）

PoC用途については、**期間制限なく自由にご利用いただけます。**

### 禁止事項

以下の利用は禁止されています：

- 商用利用（製品・サービスへの組み込み、収益化を伴う利用）
- 本番環境での利用（運用システムへの組み込みを含む）

### 商用利用について

商用利用または本番環境での利用をご希望の場合は、
**別途ライセンス契約が必要です。**

ご相談は Issue または直接ご連絡ください。

### 免責事項

本ソフトウェアは現状有姿（AS IS）で提供されます。
本ソフトウェアの利用によって生じたいかなる損害についても、作者は一切の責任を負いません。

---

※詳細な利用条件は `LICENSE` ファイルをご確認ください。


## 連絡先
商用利用したい場合は、あなたの使い方（ユースケース）を教えて連絡してください
fapow.contact[at]gmail.com

## 特許に関する注意

本リポジトリには、日本で特許取得されている技術に関連する実装が含まれます。

当該特許権は現在、日本国内において有効です。
ただし、本リポジトリおよび関連技術の商用利用を許諾するものではありません。

商用利用または製品への組み込みを検討する場合は、事前にご連絡ください。