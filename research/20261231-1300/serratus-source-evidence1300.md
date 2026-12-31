# 前鋸筋の付着モデル：根拠と未決定事項
研究候補の根拠整理のみ。現行の付着点・公開版は変更しない。実際の組織付着の確定、医学的な妥当性の保証はできない。

- [Anatomical characteristics of the upper serratus anterior: cadaver dissection (2003)](https://pubmed.ncbi.nlm.nih.gov/12968858/)：13側の解剖で上部の肋骨側付着に個体差があり、肩甲骨上角側は全例で確認された。
- [A novel cadaveric study of the morphometry of the serratus anterior muscle (2016/2017)](https://pubmed.ncbi.nlm.nih.gov/27757809/)：8筋の解剖で、肋骨1・2上側の束は上角、2下側・3の束は内側縁、4以降の束は主に下角に付着した。上・中・下部を区別する根拠であり、この特定のアトラス頂点の付着を立証するものではない。
- [Muscular attachments along the medial border of the scapula (1986)](https://pubmed.ncbi.nlm.nih.gov/3088749/)：60成人の解剖資料では前鋸筋が上下角の周囲に付着し、菱形筋などの筋膜との重なりも観察された。近接・重なりだけで固定点を自動的に選ぶのは不十分。

現行 stock モデルでは重み1（肩甲骨固定代理点）なし、重み0（体幹固定代理点）の原形状頂点 56,829。元の肩甲骨から0.1mm以内かつ右肋骨より肩甲骨に近い頂点1,297、そのうち29点は現行体幹固定代理点。肩甲骨剛体運動との数値比較では stock raw guide 中央値38.06mm差、現行条件を保った独立チャート42.23mm差。いずれも組織付着を測定した値ではない。現行条件と原資料の矛盾候補として別モデルを比較する判断待ち。別候補を認められた場合のみ、上角・内側縁・下角、肋骨側、隣接筋膜の領域を分けて根拠に照合し、未知の頂点は不確実性として保持する。既存モデル・LAT固定点・滑走型は保持。
