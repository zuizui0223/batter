# 森林内の二層を地図にする ― 英国の低層観測と林冠予測

**同じ種でも、別の森林での上下比をそのまま使うと、英国で多く記録される層まで逆に予測した。** イングランドの検証済み全国調査を使って2種の林内低層の活動指数を地図化し、英国を学習に使わずに林冠への換算を試した。これは位置と高さ区分を持つ活動量の試作モデルである。地図に載せる上層と下層の比は各種・各シナリオ内で一定であり、英国の森林ごとに上下比がどう変わるかはまだ学習できていない。

![イングランドの森林調査区における下層予測と2通りの林冠予測](woodland_layers.png)

[公共GISで開けるGeoJSON](woodland_layers.geojson)・[全区画の低層値と林冠シナリオ](tile_predictions.csv)・[空間保留の成績](spatial_scores.csv)。GeoJSONの各ポリゴンは公開された粗い区画、各行は1種×1区画。属性の `lower_cv_index` は保留した区画の低層予測、`upper_europe_scenario` は欧州大陸の同種の実測から換算した林冠値、`upper_amana_traits_scenario` と `upper_amana_phylo_mass_scenario` はアマゾンの別種で学習した2モデルの林冠値。高さ方向は離散区分とし、英国の未測定の樹高をポリゴンに与えていない。

## 全国調査で検証できた水平成分

英国のNational Woodland Bat Survey 2021–24の公開CSVは1,813行、310個のNFI調査区、位置を粗くした289公開区画。約2 mの録音機で得られた5秒区間の検出を時間当たりに集計し、分類誤差を補正した原資料の活動指数を用いた。全区画に近い範囲で区別でき、既存の大陸側の資料から少なくとも2森林で数値の上下比を得られた同属の2種を試作に選んだ。登録されていない種・地点の組にはゼロを補っていない。*P. pipistrellus* は310調査区／289公開区画、*P. pygmaeus* は306／286。ユーザーの着想となった *Plecotus auritus* は英国低層280調査区、*Rhinolophus ferrumequinum* は52調査区に記録されているが、ここに接続した上下層の資料には、この2種を個別に評価できる比較がそろわなかった。[全国調査と公開データ](https://www.data.gov.uk/dataset/5aab3da3-6074-48cc-9828-fa51d9972ee7/national-woodland-bat-survey-verified-bat-activity)・[公式の測定方法と限界](https://environment.data.gov.uk/api/file/download?fileDataSetId=552656e0-93a7-4ad9-9d9f-f186b3b5836c&fileName=National+Woodland+Bat+Survey+Evidence+Pack+2021-24.pdf)・[全分類群の収録数](coverage.csv)

各公開区画では `log(1+活動指数)` を観測地点・夜数で重み付けして平均した。その後は区画を等重みにしてガウス距離カーネルで空間予測した。100 km格子の1ブロックずつを丸ごと外し、保留区画のいずれかから矩形間距離15 km以内の学習区画も外した。公開区画の中心は距離計算専用で、録音機の正確な位置を表さない。各区画を保留した予測を逆変換して収録したため、異常に大きな観測値の影響を抑えた典型的な活動指数として読める。未調査地域全体を塗り分けていない。

|種|空間ブロック|場所を使わない基準のRMSE|75 km幅の予測のRMSE|
|---|---:|---:|---:|
|*P. pipistrellus*|22|1.3173|1.3165|
|*P. pygmaeus*|22|1.4036|1.4029|

RMSEは対数尺度で小さいほど良い。地点・夜数での重み付けを外した結果、50・100 km幅の結果も公開した。位置から得た誤差の減少は小さく、図の区画間の模様に強い生息地選好を読み取る根拠はない。今回の評価は活動指数について行った。占有確率・採餌成功・未観測域の密度への較正は行っていない。

## 英国の森林を使わずに予測した鉛直成分

欧州大陸では同種を上下で同時観測し、両層で記録があり、合計5記録以上の森林について上層／下層を計算した。上側と下側の名目努力が等しい対を使い、一方が0の場合は上下比の幾何平均に入れなかった。ドイツの検出分、スイスの音響シーケンス、ベラルーシの活動分という異なる測定を、森林内の比にして各森林を等重みとした。この計数単位・機器の違いが比を変える可能性は残る。スイスは地域集計1単位、ベラルーシはE1閉鎖林冠の同時7夜。英国の保留資料では調査設計・林冠高度も異なる。[入力と除外](height_counts.csv)・[関連原著と観測配置](../structure_height_transfer/RESULTS_JA.md)

|英国の対象種|各森林での上層／下層|欧州の同種を等重みで統合|アマゾンの系統＋体重|アマゾンの追加形質モデル|
|---|---|---:|---:|---:|
|*P. pipistrellus*|スイス 33,827/38,402 = 0.881、ドイツ 18/79 = 0.228|0.448|2.52|2.87|
|*P. pygmaeus*|スイス 75/130 = 0.577、ベラルーシ 4/6 = 0.667|0.620|形質完備の共通名簿外|同左|

アマゾン側はbatterで既に固定したAmanãの7種（3層合計5記録以上）のモデルを再実行した。各層の努力を考慮し、未知の英国種へ等努力で投影した高層と低層の予測比を使った。基準モデルは系統と体重、追加モデルは翼の縦横比、反響定位音、食性を含む。複数の形質を同時に加えており、翼単独の利得としては読めない。学習を10記録以上の6種に絞っても *P. pipistrellus* の予測は基準1.95、追加形質1.35で、ともに上層が多い向きだった。[全比率](height_predictions.csv)・[既存モデルの実装](../structure_height_transfer/analyze.py)

英国で独立に観測されたLeighton Hanging（Somerset、2 m対10 m）とSwanton Novers（Norfolk、2.5 m対10–15 m）では、調査期間全体で**両種とも林冠の活動が多い**と報告された。Leighton Hangingの *P. pygmaeus* は春に下層、夏に林冠に偏り、通算の方向は通年の法則を意味しない。英国の2森林の報告はモデルの係数に使わず、発表済みの方向だけを探索的に照合した。結果を読む前に登録した盲検試験ではない。ここで数値を再現できたのは大陸側の比率と英国低層の空間成績で、英国林冠の絶対値・倍率の大きさはこの照合では評価できない。[Somersetの原著](https://bioecoss.blob.core.windows.net/bioecoss/PDF/Staton_Poulton.pdf)・[Norfolkのプロジェクト報告](https://cdn.bats.org.uk/uploads/pdf/Project-summary-report-with-recommendations-1.pdf?v=1551983317)・[英国2森林での方向照合](uk_direction_checks.csv)

したがって、*P. pipistrellus* の英国林冠指数は、同一の低層予測から出発しても、欧州同種比とアマゾン追加形質で約6.4倍開いた。プロトタイプはどちらの仮定が地図を変えるかを示す。英国で上層が多いという方向は系統＋体重でも予測できたため、英国2森林から翼の追加効果を主張できない。

## 論文の独自性と、3D SDMに残る検証

翼と採餌ギルドの系統比較や、翼と高さ利用の対応そのものには先行例がある。今回の独自比較は、英国の同じ対象種・同じ低層分布に対し、「同じ種の別森林の実測」と「異なる種群からの形質予測」が方向まで一致するかを直接評価し、地図の違いを数値化したことにある。これを世界初の現象、森林間で単調に失われる予測力、競争や最適採餌の証明とは位置づけない。今後、英国または他地域の複数の独立森林で同一水平位置の高さ別記録、層別実稼働時間、樹高・葉群密度を対応させれば、森林ごとに上下比が変わるモデルを学習し、森林を丸ごと保留して現在の一定比モデルと競わせることができる。[既存の系統比較](https://doi.org/10.1093/biolinnean/blad157)・[翼と鉛直利用を同時に測ったマレーシアの研究](https://www.cambridge.org/core/journals/journal-of-tropical-ecology/article/abs/habitat-structure-wing-morphology-and-the-vertical-stratification-of-malaysian-fruit-bats-megachiroptera-pteropodidae/51A534E21850255106D4ABE17286E815)

## 再現と帰属

その後の[資源利用と気候ニッチを統合した二層ラスター](../resource_climate_layers/RESULTS_JA.md)では、各セルの気候を分布域の気候ニッチに照らし、各種の採餌法・食性・翼・声から下層と林冠への配分を推定した。国をまたぐ実測の種対、洞窟の群集、斜面での個体移動の結果も併記した。

このディレクトリで `python -B project_layers.py` と `python -B plot_layers.py` を実行すると、同封の抽出表から予測・スコア・地図を再生成できる。元CSVから作り直す場合は `project_layers.py --source "National Woodland Bat Survey Data 2021-24.csv"` を使用する。SHA-256は `8556647d60d288a3e98a872afd9a5623f5c6a0d09fae84388e81b2fb47b61bd7`。NWBSの原観測と分類補正はForestry CommissionとBat Conservation Trustによる。英国公開区画、抽出表およびその派生物に含まれる公的情報は © Forestry Commission & Bat Conservation Trust copyright and/or database right 2026、Open Government Licence v3.0。英国・ドイツ・スイス・ベラルーシ・ブラジルの原研究者に各観測を帰属する。[OGL v3.0](https://www.nationalarchives.gov.uk/doc/open-government-licence/version/3/)
