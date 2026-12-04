# 欧州外の鳥の調査地点から出発する方向別比較

鳥の種共有を算出する前に、台湾の全国繁殖鳥調査と豪州の全国Birdataを選定した。既知の廃線との近接を地域選択に使わず、対象季節の実調査位置から原点を共通にした200 km等積格子を決める。台湾は2020～22年、3～6月の調査プログラムのうち同一調査区・年で2巡を確認できる第1巡を使う。標高により繁殖時期が異なるため当地の調査順を優先する。豪州では熱帯の雨季に依存する繁殖を避け、南緯30度以南の2020～24年9月1日～10月8日を南半球の春前半と定義する。豪州の暦窓は群集全種の実際の産卵日と一致すると仮定しない。

台湾は同じ6分定点・同じ記名調査者（チームを含む）。豪州は同じ記名調査者の同じ定時間法に限定し、2 ha・20分の地域調査は定点カウントと別に報告する。3地点全体を調べた日付の差は最大7日とする。鳥種の照合前に[元の方向・距離条件](hwi_directional_design_ja.md)と周辺半径200 mの植生条件を適用する。鉄道線形、地表か地下か、観察年における運行状態を照合する。廃線は線路中央の開放が2017・18年と調査前年・当年にも残る場合と、当初開放だった断面の中央・両側が直近2年で樹木に変わった場合を分ける。分類できない廃線は別掲する。

主応答は低HWI群の「沿線Jaccard－横断Jaccard」から高HWI群の同じ差を引いた値。用いる場所の順位や幾何形状の採否をこの応答から決めない。現役線での符号と区間をフランスの予測と照合し、樹木化に伴う減衰には同じ格子・年・季節・調査法で比較できる現役線または開放廃線を求める。区分間も距離・周辺被覆を合わせる。同じ路線・年の複数組を平均し、年、路線、格子の順に等重みとする。5格子未満は記述値、分母が空のJaccardと欠けた対照の効果は未推定とする。


## 原資料を調べて追加した比較

当初の候補は台湾と豪州だった。豪州原票の調査者欄には組織名しかなく、記名者一致の条件を通る訪問は0件だった。そこで時間、調査法、参加人数1人を一致させる追加比較を設定した。提供者の調査法一覧から5分定点を特定し、2 ha・20分の面積調査と分けて全国アーカイブを再抽出した。

次に、米国国立公園局の再訪記録からペンシルベニア・バージニア両州の8公園を選んだ。いずれも調査者が識別でき、5月15日～6月15日の第1訪問後に同年同定点で再訪のあるケースに限定した。全10分のうち最初の5分、半径50 mまでの検出を使う。州の鉄道地図には歩道化した旧線も含めた。連邦の鉄道中心線だけから得た組を州地図に重ね、最寄りの線路区分が替わる場合は現役線の再現判定から外した。

調査点の近傍で樹木化区間を探索した後、調査位置の多い格子の内部全域にも検索を広げた。台湾は全5格子、米国は位置数上位2格子の対象州内、豪州は面積調査と5分定点の位置数上位各6格子を対象とし、それぞれ鳥の調査があった最終年を使う。この追加探索は景観として比較対象が存在するかを調べるもので、鳥の効果量の推定には使わない。台湾集集線の運行区分は調査日と交通部の記録で解決し、豪州エア半島南部の現役表示は州の最終列車記録で修正した。

## 再計算

作業場所をリポジトリ直下とし、大容量原票は隣接する `../birdfirst` に置く。使用版の原票ハッシュと地図の取得先は[入力一覧](bird_first_inputs.json)に記録した。AVONETは既存の `../bbs_replication/avonet_official.xlsx` を使う。台湾・ペンシルベニアの年月付き地図の読み込みには pyosmium を使う。

```text
python scripts/bird_first_download.py ../birdfirst taiwan.zip birdata.zip nps.csv tw20.pbf tw23.pbf pennsylvania20.pbf
python scripts/bird_first_sources.py taiwan ../birdfirst
python scripts/bird_first_sources.py australia ../birdfirst
python scripts/bird_first_sources.py aus_map ../birdfirst
python scripts/bird_first_sources.py nps ../birdfirst
python scripts/bird_first_railways.py ../birdfirst
python scripts/bird_first_us_railways.py
```

地域コード `tw`、`au`、`us` ごとに `bird_first_direction.py` を `generate`、`evaluate`、`landscape` の順で実行する（例 `python scripts/bird_first_direction.py generate tw`）。続いて以下を実行する。公開サーバーの更新でファイル版が替わると最終検証は一致しない。照合表と同じ版の原票で比較する。

```text
python scripts/bird_first_grid_landscape.py tw --number 2
python scripts/bird_first_grid_landscape.py tw --start 3 --number 3
python scripts/bird_first_grid_landscape.py au --number 2
python scripts/bird_first_grid_landscape.py au --start 3 --number 4
python scripts/bird_first_grid_landscape.py au --au-frame point --number 6
python scripts/bird_first_grid_landscape.py us --number 2
python scripts/bird_first_us_centerlines.py
python scripts/bird_first_victoria.py
python scripts/bird_first_verify.py
```
