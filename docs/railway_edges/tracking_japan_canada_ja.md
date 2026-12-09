# 日本・カナダの運休線で実際に追跡された鳥

カナダのParksville–Courtenayでは、運休から1～2年後の冬に同じハクトウワシが線路近くで繰り返し測位された。日本のふるさと銀河線では、運休3年後の2009年に3羽のオオハクチョウの測位点が沿線に入った。カナダの色足環記録では、運休前に沿線で標識されたムラサキツバメ1羽が運休後に270.5 km離れた米国で生きて確認された。運休による経路変更や低HWI種の往来の変化を推定するための、同じ沿線での前後の追跡系列は得られなかった。

## 線路からの距離と運休前後

鳥の移動方向を見る前に、対象を三江線、夕張支線、ふるさと銀河線、Parksville–Courtenay、Parksville–Port Alberniの5線とした。比較年は運休年を挟む前後各2暦年。運休年の記録は別集計した。線路への接近を250 m、1 km、5 kmで集計し、25 kmを周辺地域の記録の有無の確認に用いた。各地点から対象線形への最短距離を、その路線のUTM座標系で計算した。銀河線77.1 km、Courtenay線72.2 km、Alberni線53.3 kmは既存調査で対象にした区間の両端で切った線形を使った。三江線・夕張支線は既存の運休比較と同じ国土数値情報の運休線形を使った。[線路の範囲・運行の原資料](canopy_world/routes_ja.md)・[三江線・夕張支線の線形選択](timed_cessation/cover.py)

米国地質調査所（USGS）Alaska Science Centerが種別に公開した鳥類追跡29資料から、時刻・追跡個体・経緯度を伴う測位点を読んだ。解析対象は公開地図KMZの `Point` とし、補間経路の `LineString` は使わなかった。重複行を除いた922,363地点記録は1993～2020年にわたる。これにWheatらのハクトウワシGPS（2010～2016年）、植田らのオオハクチョウ1羽のGPS（2016～2017年）を加えた。下表はこの31資料を対象とする。下の標識記録は別集計である。[USGS追跡資料目録](https://www.usgs.gov/centers/alaska-science-center/science/usgs-alaska-science-center-wildlife-tracking-data-collection)・[ハクトウワシの原データ](https://doi.org/10.5281/zenodo.375602)・[国内越冬オオハクチョウの原データ](https://doi.org/10.57368/data.birdresearch.20076527.v1)

| 路線（運休年） | 運休前2年・5 km以内 | 運休年・5 km以内 | 運休後2年・5 km以内 | 別の年に実際に記録された接近 |
|---|---:|---:|---:|---|
| 三江線（2018） | 0 | 0 | 0 | 全期間を通じ、25 km以内で0 |
| 夕張支線（2019） | 0 | 0 | 0 | オナガガモ6羽・8点、2008～2010年、最近2.60 km |
| ふるさと銀河線（2006） | 0 | 0 | 0 | オオハクチョウ3羽・94点、2009年の28日間。誤差が最も小さいArgos LC3の最近点は348 m |
| Parksville–Courtenay（2011） | 0 | 2点・1羽 | 147点・1羽 | 運休後2年で250 m以内6点・5日、1 km以内24点。前2年は25 km以内も0 |
| Parksville–Port Alberni（2002） | 0 | 2点・1羽 | 0 | 運休年のカモメ類2点は4.11 km以上離れた。2005～2006年にはクロガモ類1羽の7点あり |

0は公開された追跡試料で該当点を数えられなかったことを示す。個体がそこを飛ばなかった確率は算出していない。夕張支線の前2年では25 kmまで広げると1羽・20点、銀河線の後2年では1羽・8点がある。200 km格子の共有や数十km規模の通過と、線路近傍での測位は異なる。[USGSオナガガモ](https://doi.org/10.5066/P90A6HW3)・[USGSオオハクチョウ](https://www.usgs.gov/data/tracking-data-whooper-swans-cygnus-cygnus)・[USGS大型カモメ類](https://www.usgs.gov/centers/alaska-science-center/science/tracking-data-three-large-bodied-gull-species-and-hybrids-larus-spp)

### ハクトウワシの再訪と時刻の精度

Courtenay線の1羽は2011年12月に5 km以内で最初に記録された。2012年1～2月に97点・21日、2013年2～3月に50点・7日あり、最近点は104 mだった。別個体が2015年1～2月にも入った。比較対象の2年間にこの沿線で測位されたのは1羽なので、147点はその1羽の再訪を表す。原著の装置は原則1時間ごとのGPSを記録したが、資料を直接調べると、沿線5 km以内の251行（重複除外）では日時欄がすべて日付のみだった。同じ日・同じ位置の行は1点と数えた。分単位の通過方向や速度を復元できず、沿線移動・横断・止まり場のどれだったかは決められない。AVONETによるハクトウワシのHWIは41.4で、本研究の低HWI条件（21未満）には該当しない。[Wheatらの原著](https://doi.org/10.1186/s40462-017-0102-4)・[座標と日時の公開CSV](https://doi.org/10.5281/zenodo.375602)・[2011年3月のVIA Rail運休発表](https://media.viarail.ca/en/press-releases/2011/21-march-2011-via%C2%92s-victoria-to-courtenay-services-tempo)

銀河線では2009年のオオハクチョウに250 m以内の表示点が8点ある。内訳はLC2が1、LC1が2、LC0が1、LCAが3、LCBが1。LC3では同圏に入った点はなく、全クラスを含めた最近101 mもLCBだった。5 km以内にはLC3が4点あった。ハクチョウのHWIは44.8。現役の釧網本線164.9 kmではオナガガモ10羽359点、オオハクチョウ7羽109点が5 km以内にあり、北海道東部の追跡個体を検出できることは確認できた。運休と同じ年・同じ季節の個体比較は成立していない。[USGSの測位・品質管理](https://www.usgs.gov/data/tracking-data-whooper-swans-cygnus-cygnus)・[対象線と現役線](canopy_world/routes_ja.md)

## 運休をまたいで確認できた1羽の移動

2009年にCourtenay線から約520 mで標識されたムラサキツバメ（*Progne subis*）が、2013年6月にワシントン州で色足環を目視または撮影された。標識番号で結んだ2地点間の測地距離は270.5 kmだった。この記録から、同じ鳥が線路の近傍から別地域に移動し、運休から2年後にも生存していたことが分かる。移動した時期は二つの観察日の間で、途中の飛行経路は観測されていない。ムラサキツバメのHWIは52.0である。[Nakashらの北米鳥類標識原記録、2025年7月版](https://doi.org/10.5066/P1KPZGAR)・[USGSの記録コード](https://www.usgs.gov/labs/bird-banding-laboratory/science/understanding-bbl-codes)

北米鳥類標識の2025年公開版のうち、猛禽、フクロウ、キツツキ、タイランチョウ類、カラス類、シジュウカラ類、ツバメ類、キクイタダキ類、ゴジュウカラ類・ミソサザイ類などの10ファイル（group 21–30）を読んだ。BC州264,890記録から対象線を検索し、精度コード0（原資料の正確な位置）の記録を主比較とした。Courtenay線5 km以内で運休の前2年に571羽、運休年176羽、後2年に684羽が標識された。計1,431羽すべて別の標識番号で、1,430羽がムラサキツバメ、残り1羽がタイランチョウ類（Pacific-slope Flycatcher）だった。1 km以内では前444羽・後523羽、250 m以内ではどの年にも記録はない。5 km圏内で同じ鳥を繰り返し観察した記録はなく、標識数の増減は通行量の増減を意味しない。Alberni線5 km以内の2000～2004年には位置が正確な記録はなかった。[元資料のファイル・精度・標識番号の説明](https://www.sciencebase.gov/catalog/item/68837a85d4be027deba86316)

この1,431羽の標識番号を、該当種の2全域ファイルで観察地域・年を限定せず照合した。別記録は3羽に各1件あり、上記1件が生きた状態での確認だった。残りは2013年の標識地点から5.4 km先で2023年に、2011年の標識地点から3,030 km先で2017年に見つかった死亡個体。いずれも途中の移動や線路選択を復元する時系列ではない。[USGSの公開標識・再発見データ](https://doi.org/10.5066/P1KPZGAR)

## 公開範囲を確認した追加資料

BC州の野生動物調査が公開するテレメトリー原点には、全州で鳥類1,474点がある。対象2線を囲む西経125.5～124.0度、北緯48.9～49.95度の矩形で、空間検索と経緯度列による集計の双方が0件だった。太平洋のBarrow’s Goldeneyeは2006～2012年に送信機が装着されCourtenay線の運休をまたぐ候補だが、Sea Duck Joint Ventureは位置データの取得についてMovebankで連絡先を確認するよう案内している。これらを5 km圏の前後の未観測分に足していない。[BC州の公開テレメトリー層](https://delivery.maps.gov.bc.ca/arcgis/rest/services/whse/bcgw_pub_whse_wildlife_inventory/MapServer/2)・[カナダのホオジロガモ類の追跡研究](https://seaduckjv.org/meet-the-sea-ducks/barrows-goldeneye/)

日本の環境省の鳥類アトラスには個体の放鳥・回収記録がある。公表地点の表示は半径約1 kmで、2地点を結ぶ直線は飛翔軌跡を表さない。詳細データの利用は山階鳥類研究所への申請制で、タンチョウの該当図は保護上非公開。コウノトリ市民科学は色足環個体の目撃日時と市町村を確かめられるが、公開システムの開始は2018年7月で三江線の運休後に当たる。環境省が公開するガンカモ類の飛来経路図は種ごとの模式図で、線路との最近接点の計算には使っていない。[環境省鳥類アトラス](https://www.biodic.go.jp/birdRinging/)・[山階鳥類研究所の利用案内](https://www.yamashina.or.jp/hp/ashiwa/data_riyou.html)・[タンチョウの公開範囲](https://www.biodic.go.jp/birdRinging_en/atlas/Grus_japonensis/Grus_japonensis_en.html)・[コウノトリ市民科学の沿革](https://www.owss-j.com/sighting-information)・[環境省の飛来経路調査](https://www.env.go.jp/nature/dobutsu/bird_flu/migratory/ap_wr_transit26/wataridori_hiraikeiro.html)
