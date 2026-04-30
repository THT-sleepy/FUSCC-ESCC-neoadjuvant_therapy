# CD8T细胞注释过程及结果记录         (What)

* Feb 23, 2026                                 (When)
* biotrainee /home/data/t190513/FUSCC-ESCC-neoadjuvant_thrapy           (Where)
* 之前的注释没有去掉stress相关基因;另外有1群c09肿瘤和血的功能状态不太一样;希望能解决两个问题 (Why)

## 之前的注释结果
<img src="..\figures\umapCD8T.png"><br>
<img src="..\figures\1118_dotplot_CD8T.png"><br>

* 瘤内
<img src="..\figures\1118_dotplot_瘤内CD8T.png">

* 血液
<img src="..\figures\1118_dotplot_血液CD8T.png">

#### 主要是c07和c08的marker基因比如FOS,JUN,HSP*,ERG1,ATF3这些都是应该去掉的stress相关基因<br>
#### c09在肿瘤中其实是Tex(很多耗竭marker基因表达)，但在血里其实更像Tem(IL7R高表达而耗竭相关基因不明显)，比较扯的是这一群反而在血液里面更多

## 去掉解离基因重新聚类结果
<img src="..\figures\umap_CD8T_umapmd0.4_cluster.png">
