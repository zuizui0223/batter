# 出典・収録範囲と観測努力

## 野外の種別応答

|範囲|数値化した資料と収録単位|
|---|---|
|フィリピン2景観|[Ingle, Table 1, 印刷頁218](https://www.philippinemammalproject.com/uploads/1/3/6/3/136372704/ingle__1993_.vertical_stratification_of_bats_in_a_philippine_rainforest.pdf#page=4) の全19種。Makiling 1989年、上1,313、下12。上層は12地点のギャップ、地上網は3地点で林床との配置差あり。 [Duya et al., Table 1・Appendix](https://doi.org/10.3161/15081109ACC2017.19.2.007) の全8種。Palanan 2013–14年、上1,152、下91。層ごとに計15サイト。林内で尾根・水際・林縁を含む合計であり、個別の境界環境との交差表ではない。[著者の原表を含む本文](https://www.academia.edu/100470391/Spatial_Heterogeneity_of_Fruit_Bats_in_a_Primary_Tropical_Lowland_Evergreen_Rainforest_in_Northeastern_Luzon_Philippines)|
|北米1景観|[Menzel et al., Table 3, 印刷頁240](https://tethys.pnnl.gov/sites/default/files/publications/Effect-Habitat-Foraging-Bats-Menzel-et-al_2005.pdf#page=6)。米国サウスカロライナ州のマツ林、2・10・30 mで録音、表の樹冠上対樹冠下の未変換の平均 calls/night。単種4行を使用し、アカコウモリ類2種の合同行は除外。上層は樹冠外に当たる。|
|欧州2景観|[Plank et al., Table 1](https://doi.org/10.1111/j.1469-7998.2011.00859.x)。オーストリアThayatal、16地点を3回、48夜の地上・樹冠同時観測、全期間の種別シーケンス計。単一の二名法に対応する15行。[Müller et al., Table 1](https://www.waldwachstum.wzw.tum.de/fileadmin/publications/From_ground.pdf)。ドイツのBavarian Forest National Park、10林分、5位置。地上と樹冠内で検出した分数（位置1と4）を使用。単種同定12種。樹冠上の位置5は含めない。局所の空隙を測定した研究だが、ここで取得した種別の位置合計から林分ごとの空隙との対応を復元できない。|
|南米・捕獲3景観|BDFFPの[Bernard](https://doi.org/10.1017/S0266467401001079)・Silvaの林分、Rio Doceの[Gregorin](https://doi.org/10.1017/S026646741700027X)、Pinkaitiの[Peters](https://doi.org/10.1111/j.1523-1739.2006.00526.x)。[既存のbatter集計](../stratified_sdm/species_context.csv)から、原表と対応を確認済みの種を継承。稀少種・不確実な同定等を除く既存制限あり。Silvaは地上対上部3区分の合計、Petersは伐採条件ごとの明確な6種のみ。|
|南米・音響3景観|[Yoh et al., Table 1](https://doi.org/10.1371/journal.pone.0274637) の一次・二次林、樹冠対下層のバットパス、採用欄の単種10行。林縁・種群・除外欄を含めない。BDFFPは捕獲と共通の景観。[Marques et al., Table 1](https://www.mamiraua.org.br/pdf/de9a187ce1b1f7004ea2d5f24da754bd.pdf) のAmanã林内、樹冠対地上、既存照合5種。亜高木層・川辺を含めない。[Gomes et al. 公開表](https://zenodo.org/records/4019867) の仏領ギアナNouraguesの同時稼働時間に限った既存種別集計。樹冠上対下、緑塔93時間、赤塔41時間、既存照合6種。同じ調査の[生録音公開](https://zenodo.org/records/13883739)は追加森林に数えない。|
|オセアニア・別表|[Whybird 1998, Table 2](https://www.ausbats.org.au/uploads/4/4/9/0/44908845/absn11.pdf#page=34)。豪州北部クイーンズランドのMillaa Millaa近郊の熱帯雨林、道沿い、2晩計90分。機器高2.5・9.5・18 m。各層で挙がった種名を保存。Nyctimeneは目視または可聴飛翔音。各種の完全な計数がないため未記載セルを0とせず、数値予測には使わない。|

新規に手で転記した3調査の数値は [new_tables.csv](new_tables.csv) にある。音響の単位はPlankのシーケンス、Müllerの検出分、Menzelの夜率などで異なる。比較の応答は各調査内の上下差、種間で同じ努力比を仮定する。周波数別の到達距離、網回避、ギャップへの網配置などの種別バイアスは残る。報告された無記録の数値0は元表の0のみ。未調査の種・森林・高度を追加していない。

## 層別努力を原著と照合した捕獲4森林

|調査|下層努力|上層努力|原表との照合|
|---|---:|---:|---|
|Bernard|2,323 net-h|1,075 net-h|地上は林冠ギャップ内1,064＋外1,259。樹冠は1,075。[原著 Results](https://www.academia.edu/61982741/Vertical_stratification_of_bat_communities_in_primary_forests_of_Central_Amazon_Brazil)。広域統合表は層ラベルと努力が逆であり、元研究の内訳を採用。|
|Gregorin|138,240 m²·h|34,560 m²·h|8地点の下層各17,280、上層各4,320。[原著 Methods](https://www.academia.edu/34658808/Vertical_stratification_in_bat_assemblages_of_the_Atlantic_Forest_of_south_eastern_Brazil)|
|Ingle|27 net-nights|87.5 net-nights|原著Table 1とMethodsは両方とも下層27、統合表は25。原著を採用。|
|Duya|303,264 m²·h|95,472 m²·h|原著Table 1。樹冠網は地上15–25 m。広域表の相対高を使って設置高度を逆算していない。|

[森林別の結合表](forest_effort.csv)の代表座標・樹冠高は[Basham et al. 公開統合表の固定版](https://github.com/schefferslab/Vert-Strata-Meta/blob/a68a2fca81407800855ea482f94104b425911232/data/stripped_data/analysis/data_joined.csv)。樹冠高の欠測を全球地図から補う手順があり、4森林それぞれで直接測定されたとは確認できない。[原著 Methods](https://doi.org/10.1111/brv.12896)。この高さを各ネットの座標・高さ・葉密度とみなさない。二層予測は森林内に種が捕獲されている条件付きで、森林ごとの全種占有を推定していない。

## 形質と系統

- 翼の主比較は[Crane等の翼表](https://doi.org/10.5281/zenodo.4309199)から既存手順で抽出した体重g、翼面荷重N/m²、縦横比。入力ファイルのSHA-256は `99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b`。追加比較はDuya Appendixで実際に測定した8種すべての値に一律で置換。翼面荷重は体重×重力加速度／翼面積、縦横比は翼幅の二乗／翼面積。標本は多くが成体10、E. spelaeaは成体雄5。食性・系統等の結合で対象種はさらに減る。
- 食性は[COMBINE v4](https://doi.org/10.6084/m9.figshare.13028255.v4)の種別の報告値。植物・無脊椎動物の2割合を使い、合計の残りを重複列として入れない。種名が対応しない値は欠測。
- 音声は[全球329種の原資料 Supplementary Table 3](https://doi.org/10.1186/s12862-024-02231-4)。原著付録ファイルSHA-256は `57db901cdf23124ba02355a6b54622ee741c9258707e2400219d9dcb57560f16`。329行について原Word表の種名・帯域幅・持続時間・ピーク周波数を取得CSVと再照合し、全数一致。無い音声を0にしない。北米の補助比較は[SonoBat原表](https://sonobat.com/download/Eastern_NA_Acoustic_Table.pdf)の4種すべてで最大エネルギー周波数・時間・平均上下端周波数差を使う。識別しやすい探索音に限定されたライブラリであり、調査録音から形質を算出していない。
- [PHYLACINE完全系統樹](https://datadryad.org/dataset/doi%3A10.5061/dryad.bp26v20) 1,000本のうち26本目から50本間隔の20本。各樹の共有枝長を根からの深さで相関に標準化して平均。北米のEastern pipistrelleは原著名Pipistrellus subflavusと現在名Perimyotis subflavusの対応を[USFWS種評価](https://www.fws.gov/sites/default/files/documents/Tricolored_Bat_SSA.pdf)で確認。樹の同名旧属をこの1種に結合。測定値・系統を別種から補完していない。

## 探索した広域資料の範囲

[Basham等の全球公開表](https://github.com/schefferslab/Vert-Strata-Meta)のコウモリ77行は群集単位。種別の上下差を計算できない。[種子散布脊椎動物の総説](https://doi.org/10.1111/brv.12664)は研究単位の整理であり、Table S1の直接取得は403だった。[NABat](https://doi.org/10.5066/P1HDZNY9)は公開マニフェストに層別設置・稼働の列がなく、記録件数を努力に使えない。[コートジボワールTaïの9種・5,054 net-h調査](https://doi.org/10.1017/S0266467404006145)はアフリカの有力候補。今回は種×上下層の数値表と層別努力の組を取得できなかった。[他の大規模監視網、欧州森林・アジアの資料の確認履歴](../stratified_sdm/SOURCES_JA.md)。これらの欠測は不在の観測ではない。複数大陸の採餌行動を直接測った統一の種×層×努力×植生密度表も、この探索では取得できなかった。

## 再構成と検証

解析はこのディレクトリだけで実行可能。入力は records.csv、traits.csv、phylogeny.npz、forest_effort.csv、regional_wings.csv、regional_calls.csv。補助比較は主比較を見た後の探索的な仕様である。上層予測シェアは下層との合計を1とする条件付き値で、既知の調査努力と等努力の2通りを保存。大陸外の地理的出現確率や地図は出力していない。

元表からの再構成用に assemble.py（抽出ファイルのディレクトリと当時の解析ワークスペースを引数に取る）と make_phylogeny.py（PHYLACINE ZIPを渡す）を同梱した。assemble.pyは同梱の新規転記3表、親ディレクトリ下の stratified_sdm/species_context.csv、以前のbatter解析のPlank・Marques・Gomes種別集計、Müllerの[固定版転記](https://github.com/zuizui0223/batter/blob/75289d0e3813d265ddf13f98875eb07a9695663c/prospective/physical_airspace_boundary/source_extract.json)、Yohの[PLOS原著XML](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0274637&type=manuscript)、および上記の形質に依存する。採点済みの種対は独立の研究数に数えない。
