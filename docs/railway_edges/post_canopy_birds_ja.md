# 樹木被覆が続いた廃線周辺の鳥類記録

2026年12月3日。2025年にも樹木被覆を確認できた廃線3路線・6区間について、同年の鳥の種記録1,419件を取得した。豪州では同じ公開調査位置を使った開放期と樹木化後のチェックリストも得られた。論文で扱えるのは、樹木化した区間の周辺で実際に記録された鳥相と、前後比較に使える調査の範囲である。

## 衛星画像と観察年を合わせる

出発点は、運休年が分かり、2017・18年に線路中央が開放、2023・24年に中央と両脇30 mが樹木に分類された9区間である。元データから連続5断面のうち4断面以上が条件を満たす27窓を再現した。さらに**同じ断面**の中央・両脇が鳥の観察年である2025年にも樹木に分類されることを求めた。18窓が残り、重なる窓をまとめると豪州1区間、NZ 1区間、南ア4区間となった。NZのWairoa以北とStratford線の当初3区間のうち2区間は、この条件を満たさなかった。10 m画素から読み取った年次被覆であり、調査日に枝が線路上で接していたか、運休が樹木化の原因かは分からない。[年次被覆の原資料](https://ic.imagery1.arcgis.com/arcgis/rest/services/Sentinel2_10m_LandCover/ImageServer)・[断面ごとの判定](post_canopy_cover.json)・[区間と運行履歴](canopy_world/routes_ja.md)

## 2025年に記録された鳥相

| 路線 | 運休年 | 樹木区間数 | 1 km以内の鳥類記録 | 記録種数 | 低HWI／高HWI／未照合 | 500 m以内の種数 |
|---|---:|---:|---:|---:|---:|---:|
| 豪州 Lismore–Bangalow | 2004 | 1 | 1,231 | 100 | 24／72／4 | 83 |
| NZ Stratford–Okahukura | 2009 | 1 | 1 | 1 | 0／1／0 | 0 |
| 南ア George–Knysna | 2006 | 4 | 187 | 98 | 31／64／3 | 65 |

距離は公表された観察位置または調査代表点から対象線形までの最短距離。2025年のGBIF鳥類記録のうち、日付・座標・種名のある観察で、在の記録を採用した。位置が一般化・非公開の記録、地理的な問題のある記録、申告誤差が1 kmを超える記録は外した。誤差未記載の値は結果表に空欄で残した。同じGBIF記録が重なる区間にある場合は路線内で1回だけ数えた。異なるデータ提供元による同一観察の再報告までは識別できない。種数は各路線で記録された学名の重複を除いた値で、地域によって観察努力が異なる。低HWIはAVONETで21未満、高HWIは21以上。採用した学名と一意に完全一致する種を使った。[全観察のGBIF番号・日付・距離・HWI](post_canopy_occurrences.csv)・[路線別種リスト](post_canopy_species.csv)・[AVONET](https://doi.org/10.6084/m9.figshare.16586228.v7)

豪州ではBirdLife Australiaの半径500 m調査13件（6調査位置・9日）で計80種を記録した。2025年7月23日の1調査には58種が入り、低HWIが17種、高HWIが39種、未照合が2種だった。調査中心は対象区間から399 m、申告位置誤差は100 mである。南アでは7月8日に低HWIの *Hedydipna collaris*（13.8）と高HWIの *Bostrychia hagedash*（27.1）が、それぞれ線形から4 mと45 mの公開位置で記録された。同日・同じ行程名のBirda記録で、どちらも位置誤差が未記載である。NZで残ったのは *Phasianus colchicus* の1件（552 m、位置誤差244 m）だった。[豪州調査の原票例](https://www.gbif.org/occurrence/6197593581)・[Birdata調査法](https://birdata.birdlife.org.au/frequently-asked-questions)・[南アの1件目](https://www.gbif.org/occurrence/5278431776)・[2件目](https://www.gbif.org/occurrence/5279948978)

## 同じ位置を開放期と樹木化後で追えるか

最も調査数の多かった豪州で、線路中央が開けていた2017・18年の同じ範囲を検索した。線路から579 mの同じ公開位置にeBirdのリストが開放期10件（8日）、2025年43件（36日）あった。調査月が両期にあるのは7・8・12月。両期に参加した観察者IDは2人だが、同じ観察者の同じ暦月が両期にある組は0だった。GBIF版の当該リストでは所要時間・移動距離をそろえられない。Birdataの半径500 m調査では同一座標で両期に記録された地点は0。補足として座標間50 m以内で互いに最も近い調査中心を探すと2組（14.1 m、14.5 m）あり、いずれも両期に各1日、調査月は異なった。近接した調査範囲は重なりうる。[開放期リスト・対応地点](post_canopy_matched_baseline.csv)・[2025年の調査別種リスト](post_canopy_events.csv)・[検索範囲・原票照合](post_canopy_sources.json)

この1地点の前後照合は観察努力と季節が偏る。さらに全線形に投影すると、地点から最も近い線路は樹木化区間の端から線路沿いに818 m先で、周囲5断面のうち4断面では2017・18年にすでに線路中央が樹木だった。579 mは確認した樹木化区間までの距離である。前後の種リストは区間近傍の鳥相として利用できる。方向別の地点組・現役対照・開放廃線との再照合は[地域間検証](hwi_matched_transfer_ja.md)に示す。

## 原データと再計算

2025年の公表記録は [Cornell Lab of Ornithology, eBird](https://doi.org/10.15468/aomfnb)、[BirdLife Australia, Birdata](https://doi.org/10.15468/dchsnk)、[Birda](https://doi.org/10.15468/6kud7x)、[iNaturalist](https://doi.org/10.15468/ab3s5x) による。検索時の項目のハッシュと検索範囲を保存し、観察者名・私有地の観察座標は表に出していない。各観察行の元情報はGBIF番号で引ける。調査別表はeBirdとBirdataの調査IDごとの種リストで、全種報告の有無が不明の調査も含む。

```sh
python scripts/verify_post_canopy_cover.py --cache work/canopy --out docs/railway_edges/post_canopy_cover.json
python scripts/collect_hwi_canopy_birds.py --cache work/canopy/birds --reaches docs/railway_edges/post_canopy_cover.json --avonet work/avonet_official.xlsx --out docs/railway_edges
```
