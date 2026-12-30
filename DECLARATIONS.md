# Study declarations

[中文声明](#中文声明) · [Data provenance](analysis/DATA.md) · [Version comparison](analysis/VALIDATION.md)

## Project and publication status

**Window Selection Project** is the project credit for this version of *One-sided detection filters can distort estimates of immune cell distribution in breast cancer*. The English and Chinese manuscripts report one exploratory secondary analysis. The software version v0.1.1 identifies a code release. It does not indicate peer review, journal acceptance, prospective registration or a manuscript DOI. The analyses followed an earlier screen of stromal signatures. The selected score and sensitivity checks were informed by that work.

## Ethics, participation and publication consent

The project reanalyzed existing research data. It involved no new participant recruitment, contact, specimen collection, intervention or animal experiment. Consult the originating studies and repositories for their participant protections, consent procedures and conditions of use.

The research team's institutional determination for this secondary use has yet to be confirmed. No new approval number, exemption or waiver is claimed. The distribution contains no directly identifying participant information or individual-level data tables. Public dataset accessions and study-assigned example labels identify the sources of the plotted examples. Any additional requirements for publication consent remain to be confirmed.

## Authors, roles and accountability

The project name identifies this working version. The human author list, order, affiliations, corresponding author, contributor roles and approval of a final manuscript remain to be confirmed by the research team. No individual contribution has been assigned by inference. The team is responsible for checking the analyses, interpretation, references and final submission.

## Funding and competing interests

Funding sources, grant numbers and any role of funders have yet to be confirmed. Individual financial and nonfinancial competing-interest disclosures are also pending. Neither an absence of funding nor an absence of competing interests has been declared.

## Data and code

The repository provides the R package, study and plotting scripts, synthetic example, aggregate reference tables, version comparisons, and the manuscripts. Raw tissue images, sequencing matrices, clinical and patient-level tables, and derived window-level records are excluded. [Input sources and reuse conditions](analysis/DATA.md) identify the separate data needed for each analysis. [Reproduction instructions](analysis/README.md) distinguish the self-contained simulations from the two imaging series and the full local replay.

The original study scripts used their own estimators and were cross-checked against windowaudit 0.1.0. This version includes the 0.1.1 source and a numerical comparison of the estimable fits. The public edition of Figure 2A maps the original spot locations without the histology background. See [NOTICE.md](NOTICE.md) for license scope and [VALIDATION.md](analysis/VALIDATION.md) for changes in estimability.

## AI assistance and acknowledgments

OpenAI Codex assisted with programming, statistical analysis, figure production, bilingual writing and editing, and preparation of this repository. Responsibility for the scientific claims and verification rests with the human research team. No AI tool is listed as an author.

We thank the participants, original investigators and maintainers of the source datasets and software. Source citations appear in the manuscripts and the data guide.

## 中文声明

**项目与稿件状态**　Window Selection Project 为本版项目署名。中英文稿为同一项探索性二次分析。软件版本号 v0.1.1 仅用于标记代码版本。稿件尚未声明经过期刊同行评议、被接收或获得 DOI。研究未进行前瞻性注册。部分筛选与敏感性分析参考了前期结果。

**伦理与参与同意**　本研究使用已存在的研究数据，未新招募、联系或干预受试者，未采集新样本，也未开展动物实验。各数据集的伦理审批、知情同意与使用限制以原始研究及数据平台的记录为准。本次二次分析的机构伦理认定待研究团队核实，未声明获得新的批准、免审或知情同意豁免。

**发表同意与隐私**　仓库不含可直接识别个人身份的信息或患者级数据表。示例采用原研究公开的登录号或样本代号以便核查。是否须另行取得发表同意有待确认。

**作者及贡献**　个人署名、排序、单位、通信作者及联系方式、具体贡献和终稿批准均待研究团队核实。研究团队负责核验分析、解释、参考文献与定稿。

**经费与利益冲突**　资助来源、项目编号、资助方参与情况，以及各作者的经济与非经济利益冲突均待确认。目前不能据此推定无资助或无利益冲突。

**数据与代码**　仓库提供 R 包、分析及作图脚本、合成数据示例、汇总结果、版本对照和中英文稿。原始病理图像、测序矩阵、个体临床记录、患者级和窗口级明细不随仓库发布。图 2A 依据原切片实测点位重绘，移除了底图。原研究用 0.1.0 交叉核对，0.1.1 新增分离检查后的差异在版本对照中列出。

**人工智能辅助与致谢**　OpenAI Codex 辅助编程、统计分析、制图、中英文撰写和编辑及仓库整理。研究团队承担科学内容的核验责任。感谢研究参与者、原研究团队、数据维护者和相关软件作者。
