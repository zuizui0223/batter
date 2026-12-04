# 姉妹種の鉛直捕獲・採餌・時刻の照合

系統樹1,000本に基づく既存の159姉妹種候補を、ブラジルとペルーの3調査地の種名表に照合した。新たに森林別の捕獲数が揃った果実食の姉妹種対は *Rhinophylla fischerae–R. pumilio*（825本で姉妹）と *Uroderma bilobatum–U. magnirostrum*（1,000本）だった。両方を3調査地で観測した。既知の *Phyllostomus elongatus–P. hastatus* にも1調査地の低標本数の観測を追加した。合計9行は、3系統分岐・3調査地で得た種対×調査条件を表す。捕獲数と食物リストは原著者の観測で、本研究の加算は系統照合、共通努力での種間比較、森林を外した予測、および複数軸の比較である。

## 原資料と層の定義

|調査・地点|高さと採集方法|観測努力と空間単位|
|---|---|---|
|Pinkaití、ブラジル、2002年9–12月|下層の網は地面から2.6 mまで。上層の網の上端は9–21 m（平均13.4 m）。通常18–24時。|伐採区の下層・上層は約792・222、非伐採区は約994.5・309標準網時（12 m網×1時間）。公表された区画数×丸められた平均から計算した。伐採・非伐採の調査区は約4 km離れる。同じ森林として外部検証を行い、伐採区1区画には上層網がない。[原著 Table 1, pp. 1412–1414](https://doi.org/10.1111/j.1523-1739.2006.00526.x)・[著者公開本文](https://www.academia.edu/89808655/Effects_of_Selective_Logging_on_Bat_Communities_in_the_Southeastern_Amazon)|
|Madre Selva、ペルー、2004年5–8月|地表近く（要旨0–2.5 m、方法では約0.5–2.5 m）と樹冠12–20 m。|両層に網4枚ずつ、各層620網時。1森林の計221捕獲。論文原表の32種を全転記し、合計63・158を照合した。[Angulo Mori, Tablas 2, 4](https://hdl.handle.net/20.500.12737/5171)・[原版PDF](https://api-repositorio.unapiquitos.edu.pe/server/api/core/bitstreams/cdeab05e-c67c-4ebb-a0ec-7ad0ab6d3d13/content)|
|Río Itaya上流・Yanayacu、ペルー、2009年7–12月|0–10 mと10 m超。各層に同一寸法の12 m網3枚を18–24時に同時展開した。|36夜、全1,296網時。均等配分で各層648網時。果実食20種195捕獲の層別計111・84、時刻別計118・42・35は同じ195個体に一致する。地点座標は原資料のUTM範囲（18S）の中点で、個別網の位置には使えない。[Cevillano Patow & Ramos Rodríguez, Cuadro 2・Anexos 3–5](https://hdl.handle.net/20.500.12737/2016)・[原版PDF](https://api-repositorio.unapiquitos.edu.pe/server/api/core/bitstreams/e6b87294-037b-4551-87f9-8586ca8f5d21/content)|

Pinkaitíについて、各セルでは括弧内の個体数と明記されたダッシュを読んだ。*Glossophaga soricina* は著者公開テキストで4セルの位置を確定できないため空欄とした。全種の列合計は原表末尾の値と整合しないため、群集全体の層別総捕獲数は復元していない。姉妹6種の4セルはそれぞれ数またはダッシュを明示する。*Uroderma* の全8セルは既存の別ブランチの転記とも一致する。種が調査表に載らない場合と二層で0個体の条件は種対解析に加えていない。

## 果実食の姉妹種は別の森林でも高さが分かれたか

|種対（A・B）|Pinkaití 伐採／非伐採|Madre Selva|Río Itaya|
|---|---|---|---|
|A *R. fischerae*・B *R. pumilio*|A 2/0・B 1/1 ／ A 1/0・B 0/1|A 0/2・B 3/6|A 9/7・B 20/14|
|A *U. bilobatum*・B *U. magnirostrum*|A 32/24・B 4/3 ／ A 3/8・B 2/2|A 1/8・B 0/1|A 6/3・B 5/3|

各セルは下層／上層の捕獲数。伐採区の *Uroderma* は両種で上層割合がちょうど3/7。均等努力のItayaでも両対の上層割合差は絶対値2.6・4.2ポイントだった。他地域では符号が変わるが、一方の種が1–2個体の観測を含む。

各森林で「上層の単位努力当たり捕獲数／上下の単位努力当たり捕獲数の和」を種ごとに求め、B − Aの差を評価した。森林を一つ外し、残りの森林の差の平均で予測した。両条件を持つPinkaitíは条件ごとに推定して森林内で等重みとした。対の両種に1個体以上ある6予測中、差0より絶対誤差が小さかったのは *Uroderma* のItaya 1件だけだった。各種5個体以上を条件単位で要求すると2森林に残ったのは *Uroderma* のみで、2予測のうち一方は悪化、他方は差0と同じ誤差だった。各種10個体以上では森林間予測の対象がない。標本が少ない条件を用いた比率の予測であり、飛翔高度の母平均や各層での採餌の直接観測は得ていない。森林別の予測と対照誤差は [field_rank_holdout.csv](field_rank_holdout.csv) にある。

## 同じ高さを使う種の資源と時刻

|Itayaの姉妹種対|捕獲個体数 A・B|高さの重なり D|18–24時の時刻の重なり D|植物の共有／和集合（Jaccard）|原著の食物 Pianka|
|---|---:|---:|---:|---:|---:|
|*Rhinophylla*|16・34|0.974|0.754|2/18（0.111）|0.24|
|*Uroderma*|9・8|0.958|0.750|1/2（0.500）|0.71|

高さ・時刻のDはそれぞれの軸で両種の相対頻度の小さいほうを合計した値。時刻は18–20、20–22、22–24時の3区分で、*Rhinophylla* は順に11・4・1対15・13・6、*Uroderma* は8・1・0対6・0・2だった。両対は高さ・時刻の重なりが似ていた一方、観測した植物の共有度には差があった。*R. fischerae* の5植物型と *R. pumilio* の15植物型が共有するのは *Philodendron triparium* と *Philodendron* sp. 3の2型。前者からは *Piper* 2型、後者からは *Ficus* や *Cecropia* も報告された。*U. bilobatum* の2型と *U. magnirostrum* の1型はすべて *Ficus* 属で、両種から *Ficus* sp. 3が得られた。

195捕獲中100個体が捕獲袋に糞を残した。研究全体の内容記録は種子65・果肉35・昆虫2で、元資料には網に残された果実の観察もある。種別種子陽性個体数と植物ごとの個体数をこの食物表から確定できない。Jaccardは付表4の植物ID（未同定型を含む）の在不在から算出した。原著のCuadro 3は *R. pumilio* を14型とし、Anexos 4・5の植物リストはともに15型を列挙している。Piankaは公表表4の値である。各夜・各個体の高さ×時刻×食物の同時記録は公表表にはない。餌の供給高度、競争による棲み分け、遺伝子流動をこの2対の比較だけからは推定できない。

## 重複とデータ境界

- Itayaの2017年論文は2009年の採集を含み、2019年の種子食論文も同じ調査者と195捕獲を使っている。これらを追加の森林として数えていない。2017年論文が示す下層と中層の区切りも2009年の学位論文による区切りと異なる。[2017年の調査](https://doi.org/10.24841/fa.v26i2.430)・[2019年の食物報告](https://www.researchgate.net/publication/338584795_Notas_sobre_la_dieta_de_murcielagos_frugivoros_en_bosque_de_colina_Loreto_Peru)
- ペルーのYavarí–Ucayali博物誌では生態記録付き標本に限り *R. fischerae* 19/0、*R. pumilio* 32/3（下層／上層）。複数地点の合計で種×地点×層の努力が揃わないため森林別集計から外した。Cashiriari 2の報告は網80枚夜の総努力と代表的な高所の捕獲を示すが、網の層別努力と全種の層別表は与えず、*Uroderma* の上層を0としていない。[Yavarí–Ucayali](https://doi.org/10.1206/0003-0090.451.1.1)・[Cashiriari 2, pp. 110–113](https://pmb.pe/wp-content/uploads/2019/12/Archivo-01-INFORME-ANUAL-2016-pmb-final.pdf)
- フィリピンの *Ptenochirus* の層別要約は調査地域と島をまたぎ、ギニアPic de Fonの *Rhinolophus* はハープトラップと網が混在する。マレーシアの複数森林調査では層別の種リストの一部を調査地間で合算している。これらを各地域における同一方法の姉妹種別の層別数として扱っていない。[フィリピン](https://ajcb.in/journals/full_papers_dec_2023/AJCB-Vol12-No2-75868_Duco%20et%20al.pdf)・[ギニア](https://gn.chm-cbd.net/sites/gn/files/2021-12/35%20RAP%20Bulletin_PIC%20DE%20FON.pdf)・[マレーシア](https://pmc.ncbi.nlm.nih.gov/articles/PMC5893236/)

[extract_pairs.py](extract_pairs.py) を実行すると [paired_counts.csv](paired_counts.csv) を再作成する。[compare_field_axes.py](compare_field_axes.py) は20種の層別数・時刻別数、49植物型、候補対における公表の共有植物数を照合し、[各軸の結果](itaya_axes.csv)と森林別予測を再作成する。
