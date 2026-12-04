# 鳥相は線路に沿う方向でより似るか

2026年12月3日。フランスの繁殖鳥定点調査では、現役線に沿う地点どうしの種共有が横断方向を上回る差は、翼端の丸い低HWI群で +0.077、翼端の尖った高HWI群で −0.003だった。群間差は +0.080（格子単位の近似95%区間 −0.107～+0.267）。方向は縁をたどる予測に合うが、反対方向の差も許す精度である。運行終了を裏づけられた開放廃線は1路線で、樹冠が閉じた廃線の鳥相は推定できなかった。[比較設計](hwi_directional_design_ja.md)・[結果と各組の共通種数・和集合種数](hwi_directional_sites.json)

## 何を比べたか

元の全球解析と同じ200 km等積格子内で、同じ観察者または同じ記名チームが春前半と後半に調べた実地点を使った。一つの基点を共有し、同じ線形に沿う側と、線形を実際に1回横切る側とで、基点からの距離、相手地点の線路からの距離、周囲の樹木・農地・人工被覆等の割合、調査日を合わせた。現役線の2距離は平均994 mと974 m。200 kmは繰り返し比較の単位である。観察地点の間隔や個体が飛んだ距離を200 kmと解釈することはできない。2回の点調査の検出種を用い、両地点の共通種数を和集合種数で割った。植生のマッチングは地点周囲の被覆構成までで、植物種組成や通路全長の生息地の質をそろえたものではない。[STOC-EPS原票](https://doi.org/10.15468/ocucid)・[フランスの標準調査法](https://www.lpo.fr/la-lpo-en-actions/connaissance-des-especes-sauvages/suivis-ornithologiques/oiseaux-communs/stoc)

| 区分 | 組・年／路線／200 km格子 | 低HWI 沿線／横断 | 高HWI 沿線／横断 | 方向差の低群−高群 |
|---|---:|---:|---:|---:|
| 国鉄地図上の現役線 | 25／19／13 | 0.392／0.315 | 0.365／0.368 | +0.080［−0.107, +0.267］ |
| 開放が続く廃線 | 2／1／1 | 0.583／0.533 | 0.578／0.455 | −0.072、区間推定なし |
| 樹冠閉鎖への移行を確認した廃線 | 0／0／0 | — | — | 未推定 |

12,349地点・年に春の両期の有効な記録があった。幾何・距離・努力条件で194組、植生条件後に73組、年内に同じ地点を使わない選択後32組が残った。現役線の27組のうち2組は一方の比較でHWI群の和集合が空だった。他に、植生分類の定まらない路線1組と私有貨物線2組を別掲した。形質との一意な学名照合は全採用地点の検出種名90のうち84。現役線は2020年3組、2021年22組で、13格子中12格子が元の537境界のいずれかに接する。組を路線・年内で平均し、年、路線、格子の順に等重みとした。区間は13格子間のばらつきを表す。各年の種リストには見落としがあり、格子間にまたがる空間相関は残りうる。

## 閉鎖と売却の区別が結果を変えた

開放が続く廃線で運行終了を裏づけられたのは、Le Coteau–Montchanin線のうちLe Coteau–Pouilly-sous-Charlieu区間。同じ3地点の低群−高群の方向差は2020年 −0.256、2021年 +0.111。この1路線の平均が −0.072である。現役線とも比較できる共通格子は1つしかない。[沿線自治体による区間別の履歴](https://pouillysouscharlieu.fr/en-gare/)・[州の2021年現地事業資料](https://www.auvergne-rhone-alpes.developpement-durable.gouv.fr/charlieu-saint-denis-de-cabanne-pouilly-sous-a20020.html)

国鉄地図の売却済み区分だけで判定すると、アンベリュー工業団地への890605線も開放廃線に入り、2路線平均は +0.435となる。しかし事業者は国鉄から分岐する線路の維持を2021年に報告し、規制当局が公開した事業資料には2019年に約280列車とある。国鉄網からの切断は事業者の2024年報告で確認した。比較された2年の当日の通過本数は分からない。私有貨物線として別掲すると、この地点組の相対差は +0.942。低HWI群で沿線側の共通種数／和集合種数が2020年1/1、2021年3/3、横断側はそれぞれ0/1、0/3だった。廃線で鳥が線形をたどった根拠にこの値は使えない。[2021年事業報告 p.14](https://www.plainedelain.fr/wp-content/uploads/2022/05/Rapport_activite_SMPIPA_2021.pdf#page=14)・[貨物交通の資料](https://reglementation-controle.asnr.fr/content/download/197906/file/Rapport%20de%20s%C3%BBret%C3%A9.pdf#page=54)・[2024年事業報告 p.2](https://www.plainedelain.fr/wp-content/uploads/2025/10/Rapport_activites_SMPIPA_2024.pdf#page=2)

私有貨物線も現役として加えると、27組・13格子で群間差は +0.105（−0.083～+0.294）となった。地図区分と実際の鉄道利用の不一致を点検した後の追加集計である。

データ確認前の「同じ観察者」という条件を適用する際、暫定集計には組織名だけで個人も固定チームも特定できない現役線の1組が入っていた。この1組を含む26組の暫定推定は +0.037（−0.166～+0.241）。表には記名条件を満たした25組を載せた。

## 欧州外で樹冠閉鎖の対照が得られるか

フランスで距離・方向・努力条件を満たした地図上の非現役線21組の候補では、2017・18年に中央が開放され、その後2年続けて中央と両脇30 mが樹木になった断面はなかった。樹木に覆われた現在の断面があることと、調査期間にその状態へ移行したことを区別した。

豪州、カナダ、日本、ニュージーランド、南アフリカの既存の運休年付き10区間でも、200 km格子内の7,124断面を先に調べた。2017・18年に中央が開放、2023・24年には中央と両脇30 mが樹木という条件を、約500 mの5断面中4以上で満たす27窓があった。重なり・隣接をまとめると豪州Lismore–Bangalowに1か所、NZのStratford–Okahukuraに3か所、Wairoa以北に1か所、南アGeorge–Knysnaに4か所。いずれも10 m衛星分類による候補であり、林冠の枝の接触や伐採史の現地確認は含まない。NZの観光カート使用や南アの火災後の再生も解釈に関わる。[地図・運休履歴](canopy_world/routes_ja.md)・[照合した区間と年次衛星画像の識別情報](hwi_directional_dated_canopy.json)

9か所の周囲1 kmで公開eBird原票を照合した。2024年・2025年を各年通年で調べ、時期・努力・方向を絞る前でも、同一観察者がその年の異なる日に再訪した位置は1か所の候補につき最多1地点だった。3地点組が成立しない。9か所の検索範囲は一部重複し、チェックリスト数を単純合計できない。全世界の全鳥類調査を対象にした不在判定ではない。[検索条件・原票照合と各地点の件数](hwi_directional_dated_visits.json)・[Cornell eBird Observation Dataset](https://doi.org/10.15468/aomfnb)

豪州の候補は同じ日付範囲のBirdLife AustraliaのBirdataと州のBioNetでも照合した。1 km内の公表位置はそれぞれ10と6あったが、同一観察者が同じ年に再訪した位置の最大数は1と0だった。Birdataには2 ha・20分の標準調査も含まれる。南アのSABAP2が公表する約7×9 kmの調査区中心は、4か所とも1 km内に入らなかった。調査員が候補区間を訪れなかったという意味には取れない。これらの資料でも樹冠閉鎖後の方向差を識別する独立の3地点組は得られなかった。[Birdata](https://doi.org/10.15468/dchsnk)・[NSW BioNet](https://doi.org/10.15468/14jd9g)・[SABAP2の訪問範囲](canopy_world/README.md)・[追加照合の件数](hwi_directional_dated_visits.json)

その後、鳥を観察した2025年にも同じ断面で樹木被覆が続いた6区間を確かめ、3か国で鳥類の種記録1,419件を取得した。豪州1地点では衛星で開放だった時期と樹木化後のリストが得られた。元の方向別設計で必要な独立3地点を満たすかと、樹木化後の周辺の鳥種を把握できるかは別の問いである。[観察原票と開放期との対応](post_canopy_birds_ja.md)

## 再計算

フランスの原票・AVONET・鉄道地図4点のSHA-256、衛星タイルのETagは結果ファイルに保存した。鳥の観察者名と定点座標はリポジトリに再配布していない。下記で用いる作業フォルダに[STOC原票ZIP](https://apt-inpn.gbif.fr/dataset/75444185-2A1C-4086-E053-2614A8C05C76)と[AVONETの元Excel](https://ndownloader.figshare.com/files/34480856)を置く。指定した鉄道地図がなければ2018年版と2023年版を取得する。Pythonでnumpy、pandas、scipy、shapely 2、pyproj、openpyxl、requests、fsspecのHTTP対応、tifffileとLZW対応imagecodecsを使う。

```sh
python scripts/analyze_hwi_directional_sites.py --stoc work/stoc.zip --avonet work/avonet_official.xlsx --before work/sncf_2018.geojson --after work/sncf_2023.json --cache work/directional_cache --out french_results.json
python scripts/screen_hwi_dated_canopy.py --cache work/directional_cache --out dated_canopy.json
python scripts/check_hwi_canopy_visits.py --reaches dated_canopy.json --cache work/visit_cache --out dated_visits.json
```
