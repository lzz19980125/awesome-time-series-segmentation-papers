# Awesome Time Series Segmentation Papers

[![Awesome](https://awesome.re/badge.svg)](https://awesome.re) ![PRs Welcome](https://img.shields.io/badge/PRs-Welcome-green)![Stars](https://img.shields.io/github/stars/lzz19980125/awesome-time-series-segmentation-papers)

## Star History

<a href="https://www.star-history.com/#lzz19980125/awesome-time-series-segmentation-papers&Date">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://api.star-history.com/svg?repos=lzz19980125/awesome-time-series-segmentation-papers&type=Date" />
    <source media="(prefers-color-scheme: light)" srcset="https://api.star-history.com/svg?repos=lzz19980125/awesome-time-series-segmentation-papers&type=Date" />
    <img alt="Star History Chart" src="https://api.star-history.com/svg?repos=lzz19980125/awesome-time-series-segmentation-papers&type=Date" />
  </picture>
</a>

## Description
This repository contains a reading list of papers on **Time Series Segmentation**. **This repository is still being continuously improved.**

As a crucial time series preprocessing technique, **semantic segmentation** divides poorly understood time series into several discrete and homogeneous segments. This approach aims to uncover latent temporal evolution patterns, detect unexpected regularities and regimes, thereby rendering the analysis of massive time series data more manageable. 

Time series segmentation often intertwines with research in many domains. Firstly, the relationship between **time series segmentation, time series change point detection,** and some aspects of **time series anomaly/outlier detection** is somewhat ambiguous. Therefore, this repository includes a selection of papers from these areas. Secondly, time series segmentation can be regarded as a process of information compression in time series, hence papers in this field often incorporate concepts from **information theory** (e.g., using minimum description length to guide the design of unsupervised time series segmentation models). Additionally, the task of decomposing human actions into a series of plausible motion primitives can be addressed through methods for segmenting sensor time series. Consequently, papers related to motion capture from the fields of **computer vision** and **ubiquitous computing** are also included in this collection.

Generally, the subjects of unsupervised semantic segmentation can be categorized into:

* ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) univariate time series: ![](https://latex.codecogs.com/svg.image?\inline&space;1\times&space;T), where  ![](https://latex.codecogs.com/svg.image?\inline&space;T) is the length of the time series.
* ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) multivariate time series: ![](https://latex.codecogs.com/svg.image?\inline&space;M\times&space;T), where ![](https://latex.codecogs.com/svg.image?\inline&space;M) is the number of variables (channels).
* ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) tensor: ![](https://latex.codecogs.com/svg.image?\inline&space;N_{1}&space;\times&space;\cdots&space;\times&space;N_{k}&space;\times&space;M\times&space;T), where ![](https://latex.codecogs.com/svg.image?\inline&space;N_{1}&space;\times&space;\cdots&space;\times&space;N_{k}) denotes the dimensions other than time and variables.

In the field of time series research, unlike time series forecasting, anomaly detection, and classification/clustering, the number of papers on time series segmentation has been somewhat lukewarm in recent years (this observation may carry a degree of subjectivity from the author). Additionally, deep learning methods do not seem to dominate this area as they do in others. Some classic but solid algorithms remain highly competitive even today, with quite a few originating from the same research group. Therefore, in the following paper list, I will introduce them indexed by well-known researchers and research groups in this field.

## Citation

🚩 2026/4/5: **If you find this repository helpful for your research, please consider citing the following paper:**

> **Zezhong Li**, Ling Wang (2026). **JT3D: Joint temporal segmentation for common pattern discovery in 3D tensor time series via segmented Gaussian modeling and information-gain**. *Neurocomputing, 682*, 133453. https://doi.org/10.1016/j.neucom.2026.133453.

> **Zezhong Li**, Wei Guo, Jianpeng An, Qi Wang, Yingchun Mei, Rongshun Juan, Tianshu Wang, Yang Li, and Zhongke Gao, **AD2T: Multivariate Time Series Anomaly Detection with Association Discrepancy Dual-Decoder Transformer,** *IEEE Sensors Journal (IEEE Sens J),* 2025. https://ieeexplore.ieee.org/document/10906418.

> Ling Wang, Qinchun Xu, **Zezhong Li**, **STANAP: Spatiotemporal Adaptive Neighborhood-Aware Prediction with Multimodal Evolution,** *Knowledge-Based Systems (KBS),* 2026. https://doi.org/10.1016/j.knosys.2026.116346.

```bibtex
@article{LI2026JT3D,
  title = {JT3D: Joint temporal segmentation for common pattern discovery in 3D tensor time series via segmented Gaussian modeling and information-gain},
  author = {Zezhong Li and Ling Wang},
  journal = {Neurocomputing},
  volume = {682},
  pages = {133453},
  year = {2026},
  issn = {0925-2312},
  doi = {10.1016/j.neucom.2026.133453},
  url = {https://www.sciencedirect.com/science/article/pii/S0925231226008507}
}

@ARTICLE{Li2025AD2T,
  author={Li, Zezhong and Guo, Wei and An, Jianpeng and Wang, Qi and Mei, Yingchun and Juan, Rongshun and Wang, Tianshu and Li, Yang and Gao, Zhongke},
  journal={IEEE Sensors Journal}, 
  title={AD2T: Multivariate Time-Series Anomaly Detection With Association Discrepancy Dual-Decoder Transformer}, 
  year={2025},
  volume={25},
  number={7},
  pages={11710-11721},
  keywords={Anomaly detection;Sensors;Transformers;Training;Time series analysis;Long short term memory;Correlation;Servers;Sensor phenomena and characterization;Measurement;Anomaly detection;association discrepancy;dual-decoder;multivariate time series (MTS);transformer},
doi={10.1109/JSEN.2025.3543835}}

@article{WANG2026STANAP,
title = {STANAP: Spatiotemporal adaptive neighborhood-aware prediction with multimodal evolution},
journal = {Knowledge-Based Systems},
volume = {348},
pages = {116346},
year = {2026},
issn = {0950-7051},
doi = {https://doi.org/10.1016/j.knosys.2026.116346},
url = {https://www.sciencedirect.com/science/article/pii/S0950705126010725},
author = {Ling Wang and Qinchun Xu and Zezhong Li},
}
```

## Some Additional Information

🚩 2024/4/28: **In fact, manually annotating segment points (change points) in large time series datasets is extremely labor-intensive and somewhat subjective. Therefore, the field of time series segmentation lacks large public datasets with ground truth, making it difficult for supervised methods to find sources of training data. Unsupervised time series segmentation also acts to some extent as an automatic annotator of segmentation points, making it easier to implement. Currently, 95% of the research work included in this repository is unsupervised.**

🚩 2024/1/27: **I have marked some recommended papers / datasets / implementations with 🌟 (Just my personal preference 😉).**

## Survey & Evaluation

NOTE: the ranking has no particular order.

|     TYPE      |               Venue               |             Paper Title and Paper Interpretation             |                             Code                             |
| :-----------: | :-------------------------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
|    Dataset    | *Comput. Sci. Math. Forum '26* | BeTiSe: A Comprehensive Benchmark Dataset for Univariate Time Series Stationarity and Structural Analysis | [BeTiSe](https://github.com/ismailguzel/betise)![Stars](https://img.shields.io/github/stars/ismailguzel/betise) [ts-detection](https://github.com/KereMath/ts-detection)![Stars](https://img.shields.io/github/stars/KereMath/ts-detection) |
|    Survey     |      *Front. Eng. Manag. '25*      | Change-point detection with deep learning: A review  |                             None                             |
|    Survey     |      *J R STAT SOC B. (JRSSB) '24*      | Automatic change-point detection in time series via deep learning  |[AutoCPD](https://github.com/Jieli12/AutoCPD)![Stars](https://img.shields.io/github/stars/Jieli12/AutoCPD)|
|    Survey     |      *Comput. Mater. Con. '24*      | Unsupervised Time Series Segmentation: A Survey on Recent Advances  |                             None                             |
|    Dataset    |     *DARLI-AP@EDBT/ICDT '23*      | Time Series Segmentation Applied to a New Data Set for Mobile Sensing of Human Activities 🌟 | [MOSAD](https://github.com/ermshaua/mobile-sensing-human-activity-data-set)![Stars](https://img.shields.io/github/stars/ermshaua/mobile-sensing-human-activity-data-set) |
|    Dataset    |     *ECML-PKDD Workshop '23*      |     Human Activity Segmentation Challenge@ECML/PKDD’23 🌟     | [Challenge Link](https://ecml-aaltd.github.io/aaltd2023/challenge.html) |
| Visualization |          *IEEE TVCG '21*          | MultiSegVA Using Visual Analytics to Segment Biologging Time Series on Multiple Scales |                             None                             |
|    Survey     | *IEEE J. Sel. Areas Commun. '21*  | Sequential (Quickest) Change Detection Classical Results and New Directions |                             None                             |
|    Survey     |       *Signal Process. '20*       | Selective review of offline change point detection methods 🌟 | [Ruptures](https://centre-borelli.github.io/ruptures-docs/)![Stars](https://img.shields.io/github/stars/deepcharles/ruptures) |
|  Evaluation   |            *Arxiv '20*            |     An Evaluation of Change Point Detection Algorithms 🌟     | [TCPDBench](https://github.com/alan-turing-institute/TCPDBench)![Stars](https://img.shields.io/github/stars/alan-turing-institute/TCPDBench) |
|    Survey     |      *Knowl. Inf. Syst. '17*      | A survey of methods for time series change point detection 🌟 |                             None                             |
|  Evaluation   |         *Inf. Syst. '17*          | An evaluation of combinations of lossy compression and change-detection approaches for time-series data |                             None                             |
|    Survey     | *IEEE Trans Hum. Mach. Syst. '16* | Movement Primitive Segmentation for Human Motion Modeling A Framework for Analysis 🌟 |                             None                             |
|    Survey     |            *EAAI '11*             |             A review on time series data mining              |                             None                             |
|    Survey     |            *CSUR '11*             |                   Time-series data mining                    |                             None                             |
|    Dataset    |             *GI '04*              |   Segmenting Motion Capture Data into Distinct Behaviors 🌟   | [Website](http://graphics.cs.cmu.edu/projects/segmentation/) |
## [David Hallac (Stanford)](https://scholar.google.com/citations?hl=zh-CN&user=o23Mn0cAAAAJ&view_op=list_works&sortby=pubdate)

|                             TYPE                             |             Venue              |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :----------------------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *KDD Workshop MiLeTS '20*    |    Driver2vec Driver Identification from Automotive Data     | [Driver2vec](https://github.com/JingboYang/driver2vec)![Stars](https://img.shields.io/github/stars/JingboYang/driver2vec) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Adv. Data Anal. Classif. '19* |  Greedy Gaussian segmentation of multivariate time series 🌟  | [GGS](https://github.com/cvxgrp/GGS)![Stars](https://img.shields.io/github/stars/cvxgrp/GGS) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *Arxiv '18*           | MASA: Motif-Aware State Assignment in Noisy Time Series Data | [MASA](https://github.com/snap-stanford/masa?utm_source=catalyzex.com)![Stars](https://img.shields.io/github/stars/snap-stanford/masa?utm_source=catalyzex.com) |
|                        *Ph.D. Thesis*                        |         *ProQuest '18*         | Inferring Structure from Multivariate Time Series Sensor Data |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |           *KDD '17*            | Toeplitz Inverse Covariance-Based Clustering of Multivariate Time Series Data 🌟 | [TICC](https://github.com/davidhallac/TICC)![Stars](https://img.shields.io/github/stars/davidhallac/TICC) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |           *KDD '17*            |   Network Inference via the Time-Varying Graphical Lasso 🌟   | [TVGL](https://github.com/davidhallac/TVGL)![Stars](https://img.shields.io/github/stars/JingboYang/driver2vec) |
## [Shaghayegh Gharghabi](https://scholar.google.com/citations?hl=en&user=EITBC1YAAAAJ&view_op=list_works&sortby=pubdate) (from [Eamonn Keogh](https://www.cs.ucr.edu/~eamonn/)'s Lab, UC Riverside)

|                             TYPE                             |   Venue    |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :--------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *DMKD '19* | Domain agnostic online semantic segmentation for multi-dimensional time series 🌟 | [Floss & datasets](https://www.cs.ucr.edu/%7eeamonn/FLOSS/)) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *ICDM '17* | Matrix Profile VIII Domain Agnostic Online Semantic Segmentation at Superhuman Performance Levels 🌟 | [Floss](https://sites.google.com/site/onlinesemanticsegmentation/) |

## [Yasuko Matsubara](https://www.dm.sanken.osaka-u.ac.jp/~yasuko/) & [Yasushi Sakurai](https://www.dm.sanken.osaka-u.ac.jp/~yasushi/) (from [Sakurai & Matsubara Lab](https://www.dm.sanken.osaka-u.ac.jp/))
|                             TYPE                             |     Venue     |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :-----------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |    *KDD '25*    | MicroAdapt Self-Evolutionary Dynamic Modeling Algorithms for Time-evolving Data Streams | [microadapt](https://github.com/yasuko-matsubara/microadapt)![Stars](https://img.shields.io/github/stars/yasuko-matsubara/microadapt) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |    *WWW '25 short*    | CyberCScope: Mining Skewed Tensor Streams and Online Anomaly Detection in Cybersecurity Systems 🌟 | [CyberCScope](https://github.com/kotaNakm/CyberCScope)![Stars](https://img.shields.io/github/stars/kotaNakm/CyberCScope) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |    *KDD '25*    | D-Tracker Modeling Interest Diffusion in Social Activity Tensor Data Streams  | [D-Tracker](https://github.com/Higashiguchi-Shingo/D-Tracker)![Stars](https://img.shields.io/github/stars/Higashiguchi-Shingo/D-Tracker) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |    *KDD '24*    | Mining of Switching Sparse Networks for Missing Value Imputation in Multivariate Time Series 🌟 | [MissNet](https://github.com/KoheiObata/MissNet)![Stars](https://img.shields.io/github/stars/KoheiObata/MissNet) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |    *WWW '24*    | Dynamic Multi-Network Mining of Tensor Time Series 🌟 | [DMM](https://github.com/KoheiObata/DMM)![Stars](https://img.shields.io/github/stars/KoheiObata/DMM) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |    *WWW '23*    | Fast and Multi-aspect Mining of Complex Time-stamped Event Streams 🌟 | [CubeScope](https://github.com/kotaNakm/CubeScope)![Stars](https://img.shields.io/github/stars/kotaNakm/CubeScope) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |   *KDD '22*   | Fast Mining and Forecasting of Co-evolving Epidemiological Data Streams 🌟 |                             None                             |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |  *CIKM '22*   |      Modeling Dynamic Interactions over Tensor Streams       | [Dismo](https://github.com/kokikwbt/dismo)![Stars](https://img.shields.io/github/stars/kokikwbt/dismo) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *CIKM '22*   | Mining Reaction and Diffusion Dynamics in Social Activities 🌟 |                             None                             |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *NeurIPS '21* |         SSMF Shifting Seasonal Matrix Factorization          | [ssmf](https://github.com/kokikwbt/ssmf)![Stars](https://img.shields.io/github/stars/kokikwbt/ssmf) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |   *KDD '20*   |  Non-Linear Mining of Social Activities in Tensor Streams 🌟  |                             None                             |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |  *ICDM '19*   |      Multi-aspect mining of complex sensor sequences 🌟       | [CubeMarker](https://github.com/TakatoHonda/CubeMarker)![Stars](https://img.shields.io/github/stars/TakatoHonda/CubeMarker) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *KDD '19*   | Dynamic Modeling and Forecasting of Time-evolving Data Streams | [OrbitMap](https://github.com/yasuko-matsubara/orbitmap)![Stars](https://img.shields.io/github/stars/yasuko-matsubara/orbitmap) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *CIKM '19*   |     Automatic Sequential Pattern Mining in Data Streams      |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *KDD '16*   | Regime Shifts in Streams: Real-time Forecasting of Co-evolving Time Sequences | [RegimeCast](https://www.dm.sanken.osaka-u.ac.jp/~yasuko/SRC/regimecast.zip) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |   *WWW '16*   |       Non-linear mining of competing local activities        | [CompCube](https://www.dm.sanken.osaka-u.ac.jp/~yasuko/SRC/compcube.zip) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |    *WWW '15*    | The web as a jungle: Non-linear dynamical systems for co-evolving online activities 🌟 | [Ecoweb & dataset](https://www.dm.sanken.osaka-u.ac.jp/~yasuko/SRC/ecoweb.zip) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *SIGMOD '14*  |  AutoPlait Automatic Mining of Co-evolving Time Sequences 🌟  | [AutoPlait](https://www.dm.sanken.osaka-u.ac.jp/~yasuko/SRC/autoplait.zip) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *ICDM '14*   |    Fast and Exact Monitoring of Co-evolving Data Streams     |                             None                             |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |   *KDD '14*   |  FUNNEL Automatic Mining of Spatially Coevolving Epidemics   | [Funnel](https://www.dm.sanken.osaka-u.ac.jp/~yasuko/SRC/funnel.zip) |

## [Bryan Hooi](https://bhooi.github.io/) (NUS)
|                             TYPE                             |     Venue      |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *TKDE '22*   | Time Series Anomaly Detection with Adversarial Reconstruction Networks 🌟 | [BeatGAN](https://github.com/BGT-M/spartan2-tutorials/blob/master/BeatGAN.ipynb)![Stars](https://img.shields.io/github/stars/BGT-M/spartan2-tutorials) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *IJCAI '19*   | BeatGAN Anomalous Rhythm Detection using Adversarially Generated Time Series 🌟 | [BeatGAN](https://github.com/hi-bingo/BeatGAN)![Stars](https://img.shields.io/github/stars/hi-bingo/BeatGAN) |
|                        *Ph.D. Thesis*                        | *ProQuest '19* | Anomaly Detection in Graphs and Time Series Algorithms and Applications |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *SDM '19*    | Branch and Border Partition Based Change Detection in Multivariate Time Series 🌟 |         [Bnb](https://bhooi.github.io/code/bnb.zip)          |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |   *SDM '19*    | SMF Drift-Aware Matrix Factorization with Seasonal Patterns  |        [smf & dataset](https://bhooi.github.io/smf/)         |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) |   *WWW '17*    | AutoCyclone Automatic Mining of Cyclic Online Activities with Robust Tensor Factorization | [AutoCyclone](http://www.cs.cmu.edu/~tsubasat/code/AutoCyclone.zip) |

## [Liangzhe Chen](https://sites.google.com/view/liangzhechen) & [Anika Tabassum](https://scholar.google.com/citations?hl=zh-CN&user=4Aw4_1sAAAAJ&view_op=list_works&sortby=pubdate) (Virginia Tech, supervised by [B. Aditya Prakash](https://scholar.google.com/citations?hl=zh-CN&user=C-NftTgAAAAJ&view_op=list_works&sortby=pubdate))
|                             TYPE                             |     Venue      |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
|                        *Ph.D. Thesis*                        | *ProQuest '21* | Explainable and Network-Based Approaches for Decision-making in Emergency Management |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *CIKM '21*   |    Actionable Insights in Urban Multivariate Time-series     | [RaTSS](https://github.com/AdityaLab/RaTSS)![Stars](https://img.shields.io/github/stars/AdityaLab/RaTSS) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *TIST '20*   | Cut-n-Reveal: Time-Series Segmentations with Explanations 🌟  | [Cut-n-Reveal](https://github.com/AdityaLab/Cut-n-Reveal)![Stars](https://img.shields.io/github/stars/AdityaLab/Cut-n-Reveal) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *AAAI '18*   |           Automatic Segmentation of Data Sequences           | [DASSA](https://github.com/lzz19980125/awesome-time-series-segmentation-papers/tree/main/DASSA-master) |
|                        *Ph.D. Thesis*                        | *ProQuest '18* |    Segmenting, Summarizing and Predicting Data Sequences     |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *vt.edu '18*  |    Segmentations with Explanations for Outage Analysis 🌟     |                             None                             |

## [Shohreh Deldari](https://scholar.google.com/citations?hl=zh-CN&user=250tnREAAAAJ&view_op=list_works&sortby=pubdate) (from [Cruise research group](https://cruiseresearchgroup.github.io/), RMIT ) &  [Flora D. Salim](https://scholar.google.com/citations?hl=zh-CN&user=Yz35RSYAAAAJ) (UNSW)

|                             TYPE                             |            Venue             |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :--------------------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |         *JAIR '24*          | Detecting Change Intervals with Isolation Distributional Kernel 🌟 | [ICD](https://github.com/IsolationKernel/Codes/tree/main/IDK/iCID)![Stars](https://img.shields.io/github/stars/IsolationKernel/Codes) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |         *IMWUT '22*          | COCOA Cross Modality Contrastive Learning for Sensor Data 🌟  | [COCOA](https://github.com/cruiseresearchgroup/COCOA)![Stars](https://img.shields.io/github/stars/cruiseresearchgroup/COCOA) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *WWW '21*           | Time Series Change Point Detection with Self-Supervised Contrastive Predictive Coding 🌟 | [TSCP2](https://github.com/cruiseresearchgroup/TSCP2)![Stars](https://img.shields.io/github/stars/cruiseresearchgroup/TSCP2) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |         *IMWUT '20*          | ESPRESSO Entropy and ShaPe awaRe timE-Series SegmentatiOn for Processing Heterogeneous Sensor Data | [ESPRESSO](https://github.com/cruiseresearchgroup/ESPRESSO)![Stars](https://img.shields.io/github/stars/cruiseresearchgroup/ESPRESSO) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *Knowl. Inf. Syst. '20*    | Unsupervised online change point detection in high-dimensional time series |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |     *WSDM Workshop '19*      | Inferring Work Routines and Behavior Deviations with Life-logging Sensor Data |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Pervasive Mob. Comput. '17* | Information gain-based metric for recognizing transitions in human activities 🌟 | [IGTs](https://github.com/cruiseresearchgroup/IGTS-python)![Stars](https://img.shields.io/github/stars/cruiseresearchgroup/IGTS-python) |

## [Peng Wang](https://scholar.google.com/citations?hl=en&user=fxcAZkoAAAAJ&view_op=list_works&sortby=pubdate) (fudan University)

|                             TYPE                             |    Venue     |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :----------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |  *ICDE '21*  | GRAB: Finding Time Series Natural Structures via A Novel Graph-based Scheme | [GRAB](https://github.com/lzz19980125/awesome-time-series-segmentation-papers/tree/main/GRAB-master) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *SIGMOD '11* |              Finding Semantics in Time Series 🌟              |                             None                             |

## [Arik Ermshaus](https://sites.google.com/view/arikermshaus) (Humboldt-Universität zu Berlin)

|                             TYPE                             |          Venue           |           Paper Title and Paper Interpretation            |                             Code                             |
| :----------------------------------------------------------: | :----------------------: | :-------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Arxiv '25* | CLaP - State Detection from Time Series| [cLaP](https://github.com/ermshaua/classification-label-profile)![Stars](https://img.shields.io/github/stars/ermshaua/classification-label-profile)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *AALTD '25* | Multivariate Human Activity Segmentation: Systematic Benchmark with ClaSP| [multivariate-clasp](https://github.com/ermshaua/multivariate-clasp)![Stars](https://img.shields.io/github/stars/ermshaua/multivariate-clasp)|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |       *VLDB '24*        | Raising the ClaSS of Streaming Time Series Segmentation 🌟 | [Clasp](https://github.com/ermshaua/classification-score-stream)![Stars](https://img.shields.io/github/stars/ermshaua/classification-score-stream) |
|                           Dataset                            | *ECML-PKDD Workshop '23* |   Human Activity Segmentation Challenge@ECML/PKDD’23 🌟    | [Challenge Link](https://ecml-aaltd.github.io/aaltd2023/challenge.html) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |        *DMKD '23*        |     ClaSP: parameter-free time series segmentation 🌟      | [Clasp](https://sites.google.com/view/ts-parameter-free-clasp/) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |        *CIKM '21*        |            ClaSP - Time Series Segmentation 🌟             |       [Clasp](https://sites.google.com/view/ts-clasp/)       |

## [Lei Li](https://lileicc.github.io/) (CMU)

|                             TYPE                             |     Venue      |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *Neurips '13*  |  MLDS Multilinear Dynamical Systems for Tensor Time Series   | [mlds](https://github.com/lileicc/mlds)![Stars](https://img.shields.io/github/stars/lileicc/mlds) |
|                        *Ph.D. Thesis*                        | *ProQuest '11* |      Fast Algorithms for Mining Co-evolving Time Series      |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *KDD '09*    | DynaMMo: Mining and Summarization of Coevolving Sequences with Missing Values 🌟 | [dynammo](https://github.com/lileicc/dynammo)![Stars](https://img.shields.io/github/stars/lileicc/dynammo) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *VLDB '10*   |      Parsimonious Linear Fingerprinting for Time Series      |   [pliF](https://lileicc.github.io/software/plif-r345.zip)   |

## [Feng Zhou](https://www.f-zhou.com/) (CMU)

|                             TYPE                             |    Venue    |             Paper Title and Paper Interpretation             |                  Code                  |
| :----------------------------------------------------------: | :---------: | :----------------------------------------------------------: | :------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *TPAMI '12* | Hierarchical Aligned Cluster Analysis for Temporal Clustering of Human Motion 🌟 | [HACA](https://www.f-zhou.com/tc.html) |

## [Chun-Tung Li](https://scholar.google.com/citations?hl=en&user=9qsSJ-0AAAAJ&view_op=list_works&sortby=pubdate) (CUHK)

|                             TYPE                             |                Venue                |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :---------------------------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *ACM Trans. Comput. Healthcare '20* | mSIMPAD: Efficient and Robust Mining of Successive Similar Patterns of Multiple Lengths in Time Series 🌟 | [mSIMPAD](https://github.com/chuntungli/mSIMPAD)![Stars](https://img.shields.io/github/stars/chuntungli/mSIMPAD) |
|                        *Ph.D. Thesis*                        |           *ProQuest '21*            | Mobile sensing based human stress monitoring for smart health applications |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |           *IEEE MASS '21*           | Repetitive Activity Monitoring from Multivariate Time Series A Generic and Efficient Approach |                             None                             |

## [Tong Hanghang](https://scholar.google.com/citations?hl=en&user=RaINcuUAAAAJ&view_op=list_works&sortby=pubdate) (UIUC)

|                             TYPE                             |   Venue   |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :-------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *Arxiv'24* |  Tensor time-series forecasting and anomaly detection with augmented causality  | None |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *WWW'21* |                Network of Tensor Time Series                 | [NET3](https://github.com/baoyujing/NET3)![Stars](https://img.shields.io/github/stars/baoyujing/NET3) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *SDM '15* |      Fast Mining of a Network of Coevolving Time Series      | [dcmf](https://github.com/kokikwbt/dcmf/tree/master) (Unofficial) ![Stars](https://img.shields.io/github/stars/kokikwbt/dcmf) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *KDD '15* | Facets: Fast comprehensive mining of coevolving high-order time | [facets](https://github.com/kokikwbt/facets) (Unofficial) ![Stars](https://img.shields.io/github/stars/kokikwbt/facets) |

## Others

|                             TYPE                             |             Venue             |             Paper Title and Paper Interpretation             |                             Code                             |
| :----------------------------------------------------------: | :---------------------------: | :----------------------------------------------------------: | :----------------------------------------------------------: |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *ECML PKDD '26* | tsseg: An Interactive Toolkit for Time Series Segmentation | [tsseg](https://github.com/fchavelli/tsseg)![Stars](https://img.shields.io/github/stars/fchavelli/tsseg) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *NEUCOM '26* | JT3D: Joint Temporal Segmentation for Common Pattern Discovery in 3D Tensor Time Series via Segmented Gaussian Modeling and Information-Gain | None |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *NeurIPS '25* | Toward Interpretable Evaluation Measures for Time Series Segmentation | [Seg-Eval](https://github.com/fchavelli/seg-eval)![Stars](https://img.shields.io/github/stars/fchavelli/seg-eval)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *VLDB Ph.D. Workshop '25* | Toward Interpretable Methods for Time Series Analytics| None|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *SIGMOD '25* | ISSD: Indicator Selection for Time Series State Detection| [ISSD](https://github.com/Lab-ANT/ISSD)![Stars](https://img.shields.io/github/stars/Lab-ANT/ISSD)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *ICML '25 Workshop* | Do Large Foundation Models Improve Time Series Segmentation An Industrial Case Study in Oil and Gas Drilling| None|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Sci. Adv. '25* | Deep manifold learning reveals hidden developmental dynamics of a human embryo model| [code](https://github.com/kejiechen/embryoid_developmental_dynamics/tree/master), [dataset](https://datadryad.org/dataset/doi:10.5061/dryad.9s4mw6ms0)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *CIKM '25* | PromptTSS A Prompting-Based Approach for Interactive Multi-Granularity Time Series Segmentation| [PromptTSS](https://github.com/blacksnail789521/PromptTSS)|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *TKDE '25* | B-CAVE: A Robust Online Time Series Change Point Detection Algorithm Based on the Between-Class Average and Variance Evaluation Approach| [B-CAVE](https://github.com/Adeep2021/B-CAVE)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Information Fusion '25* | Identifying the temporal distribution structure in multivariate data for time-series segmentation based on two-sample test| [MIDAST](https://zenodo.org/records/15352990)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *IEEE/CAA Journal of Automatica Sinica '25* | Multi-Scale Time Series Segmentation Network Based on Eddy Current Testing for Detecting Surface Metal Defects| [MSSN](https://github.com/ShawniLee/MSSN)![Stars](https://img.shields.io/github/stars/ShawniLee/MSSN)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *CEP '25* | Enhanced variational autoencoder with continual learning capability for multimode process monitoring| None|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *IEEE IOTJ '25* | Multidimensional Time Series Segmentation of Human Activity Without Prior Knowledge| None|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *IEEE TIM '25* | Unsupervised Fault Detection Method via Time-Series Segmentation and Contrastive Masking Learning| None|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *MSSP '25* | An evolutionary vehicle scanning method for bridges based on time series segmentation and change point detection| None|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *OE '25* | SteadySeg Improving maritime trajectory staging by steadiness recognition| None|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *Applied Energy '25* | Is it returning too hot Time series segmentation and feature clustering of end-user substation faults in district heating systems| [code](https://github.com/DanLeiria/phd/tree/main/chpt5-fdd-in-district-heating/paper-7-scripts)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *AISTATS '24* | Unsupervised Change Point Detection in Multivariate Time Series| None|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *ACM AAIA '24* | Detecting State Correlations between Heterogeneous Time Series| None|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *KNOWL INF SYST. (KAIS) '24* | Optimal online time-series segmentation| [OSFS](https://github.com/ma1capoa/OSFS_Method)![Stars](https://img.shields.io/github/stars/ma1capoa/OSFS_Method)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *AEI '24* | SIMTSeg: A self-supervised multivariate time series segmentation method with periodic subspace projection and reverse diffusion for industrial process| None|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Def Technol. '24* | An air combat maneuver pattern extraction based on time series segmentation and clustering analysis| None|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *Phys. A '24* | An adaptive time series segmentation algorithm based on visibility graph and particle swarm optimization| [VG-APSO](https://zenodo.org/records/4542567)|
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *CIKM'24* | Towards Uncertainty Quantification for Time Series Segmentation | [UQ-TSS](https://github.com/ecdraayer/UQ-TSS)![Stars](https://img.shields.io/github/stars/ecdraayer/UQ-TSS)|
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *SDM'24* | Pattern-based Time Series Semantic Segmentation with Gradual State Transitions | [Patss](https://gitlab.kuleuven.be/u0143709/patss) [Dataset](https://rdr.kuleuven.be/dataset.xhtml?persistentId=doi:10.48804/G2YRDR) |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *TKDE'24* | Discovering Dynamic Patterns From Spatiotemporal Data With Time-Varying Low-Rank Autoregression | [Vars](https://github.com/xinychen/vars)![Stars](https://img.shields.io/github/stars/xinychen/vars) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *WWW '24*    | E2Usd: Efficient-yet-effective Unsupervised State Detection for Multivariate Time Series 🌟 | [E2Usd](https://github.com/AI4CTS/E2Usd)![Stars](https://img.shields.io/github/stars/AI4CTS/E2Usd) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *Information Fusion '24*    | MultiBEATS Blocks of eigenvalues algorithm for multivariate time series dimensionality reduction 🌟 | [MultiBEATS](https://github.com/auroragonzalez/multiBEATS)![Stars](https://img.shields.io/github/stars/auroragonzalez/multiBEATS) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *Information Sciences '24*   | Memetic segmentation based on variable lag aware for multivariate time series 🌟 |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *TKDE '23*           | Change Point Detection in Multi-channel Time Series via a Time-invariant Representation 🌟 | [MC-TIRE](https://github.com/caozhenxiang/MC-TIRE)![Stars](https://img.shields.io/github/stars/caozhenxiang/MC-TIRE) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |           *TII '23*           | A Boundary Consistency-Aware Multitask Learning Framework for Joint Activity Segmentation and Recognition With Wearable Sensors | [Coming soom](https://github.com/xspc/Segmentation-Sensor-based-HAR) 🙃 |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *SIGMOD '23*           | Time2State: An Unsupervised Framework for Inferring the Latent States in Time Series Data 🌟 | [Time2State](https://github.com/Lab-ANT/Time2State)![Stars](https://img.shields.io/github/stars/Lab-ANT/Time2State) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *TKDD '23*           |        Modeling Regime Shifts in Multiple Time Series        |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |     *World Wide Web '23*      | Anomaly and change point detection for time series with concept drift |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *EAAI '23*           | PrecTime A deep learning architecture for precise time series segmentation in industrial manufacturing operations |[Dataset](https://github.com/boschresearch/Hydraulic-EoL-Testing/?tab=readme-ov-file)|
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *JASA'22* |                Factor Models for High-Dimensional Tensor Time Series                 | None |
| ![spatio-temporal forecasting](https://img.shields.io/badge/-Tensor-blue) | *JSS'22* |                Analysis of Tensor Time Series: tensorTS                 | [tensorTS](https://github.com/ZeBang/tensorTS)![Stars](https://img.shields.io/github/stars/ZeBang/tensorTS) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *IMWUT '22*          | ColloSSL Collaborative Self-Supervised Learning for Human Activity Recognition 🌟 | [collossl](https://github.com/akhilmathurs/collossl)![Stars](https://img.shields.io/github/stars/akhilmathurs/collossl) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *MSSP '22*           | A multivariate time series segmentation algorithm for analyzing the operating statuses of tunnel boring machines |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |      *Technometrics '22*      | Bayesian Hierarchical Model for Change Point Detection in Multivariate Sequences | [Supplementary Materials](https://doi.org/10.1080/00401706.2021.1927848) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |    *Neurips Workshop '22*     |                 Are uGLAD? Time will tell! 🌟                 | [tGLAD](https://github.com/Harshs27/tGLAD)![Stars](https://img.shields.io/github/stars/Harshs27/tGLAD) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |  *Applied Intelligence '22*   |  Change point detection for compositional multivariate data  |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *ICDM '22*           | Change Detection with Probabilistic Models on Persistence Diagrams |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *EAAI '22*           |   Graft : A graph based time series data mining framework    |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |        *GLOBECOM '22*         | Multi-level Contrast Network for Wearables-based Joint Activity Segmentation and Recognition |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |           *ESWA '22*            | Real-time Change-Point Detection A deep neural network-based adaptive approach for detecting changes in multivariate time series data |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |  *npj digital medicine '21*   |      U-Sleep: resilient high-frequency sleep staging 🌟       |              [website](https://sleep.ai.ku.dk/)              |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |        *IEEE TSP '21*         | Change Point Detection in Time Series Data Using Autoencoders With a Time-Invariant Representation 🌟 | [TIRE](https://github.com/deryckt/TIRE)![Stars](https://img.shields.io/github/stars/deryckt/TIRE) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *IJCNN '21*          | A Transferable Technique for Detecting and Localising Segments of Repeating Patterns in Time series |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *IOTJ '21*           | DeepSeg Deep-Learning-Based Activity Segmentation Framework for Activity Recognition Using WiFi | [DeepSeg](https://github.com/ChunjingXiao/DeepSeg)![Stars](https://img.shields.io/github/stars/ChunjingXiao/DeepSeg) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |  *Information Sciences '21*   | Change-point detection based on adjusted shape context method cost |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |           *KDD '21*           |      Statistical Models Coupling Allows for Complex Local Multivariate Time Series Analysis        |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |        *IEEE TCYB '20*        | An Online Unsupervised Dynamic Window Method to Track Repeating Patterns From Sensor Data 🌟 |             [FingdingIOR](https://goo.gl/TV1seZ)             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *Pattern Recognit. Lett. '20* |     A new approach for optimal time-series segmentation      |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |           *SDM '20*           |      Lag-aware multivariate time-series segmentation 🌟       |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) | *Pattern Recognit. Lett. '20* | Memetic algorithm for multivariate time-series segmentation 🌟 | [ma_mts](https://github.com/hlim-kist/ma_mts)![Stars](https://img.shields.io/github/stars/hlim-kist/ma_mts) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |         *ICASSP '20*          |          Modeling Piece-Wise Stationary Time Series          |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |         *Neurips '19*         | U-Time: A Fully Convolutional Network for Time Series Segmentation Applied to Sleep Staging 🌟 | [U-Time](https://github.com/perslev/U-Time)![Stars](https://img.shields.io/github/stars/perslev/U-Time) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |     *Neurocomputing '19*      | A hybrid dynamic exploitation barebones particle swarm optimisation algorithm for time series segmentation | [tssa](https://github.com/ayrna/tssa?tab=readme-ov-file)![Stars](https://img.shields.io/github/stars/tssa?tab=readme-ov-file) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *TKDE '18*           | BEATS Blocks of Eigenvalues Algorithm for Time series Segmentation 🌟 | [BEATS](https://github.com/auroragonzalez/BEATS)![Stars](https://img.shields.io/github/stars/baoyujing/NET3) |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |          *Arxiv '18*          | Time Series Segmentation through Automatic Feature Learning 🌟 |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) | *Applied Soft Computing '16*  | Change points detection in crime-related time series An on-line fuzzy approach based on a shape space representation |                             None                             |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |          *WACV '16*           | Decomposing Time Series with application to Temporal Segmentation 🌟 | [Hog1D](https://github.com/AjeyPaiK/HOG1D) (Unofficial) ![Stars](https://img.shields.io/github/stars/AjeyPaiK/HOG1D) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |   *J. Am. Stat. Assoc. '14*   | A Nonparametric Approach for Multiple Change Point Analysis of Multivariate Data |                             None                             |
| ![univariate time series forecasting](https://img.shields.io/badge/-Univariate-brightgreen) |     *Neural Networks '13*     | Change-point detection in time-series data by relative density-ratio estimation 🌟 | [RuLSIF](https://github.com/anewgithubname/change_detection?tab=readme-ov-file) ![Stars](https://img.shields.io/github/stars/anewgithubname/change_detection?tab=readme-ov-file) |
| ![multivariate time series forecasting](https://img.shields.io/badge/-Multivariate-red) |     *Frontiers in Neurorobotics Volume 11 - 2017*     | Segmenting Continuous Motions with Hidden Semi-markov Models and Gaussian Processes | [GP-HSMM](https://github.com/naka-lab/GP-HSMM) ![Stars](https://img.shields.io/github/stars/naka-lab/GP-HSMM) |
