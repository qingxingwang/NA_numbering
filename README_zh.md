# NA Numbering Tool

[**English**](README.md) | [**中文**](README_zh.md)

## 简介 (Overview)
本工具用于将输入的甲型流感病毒（Influenza A Virus, IAV）神经氨酸酶（NA）氨基酸序列，通过多序列比对（Multiple Sequence Alignment, MSA）映射到标准的 N1 和 N2 氨基酸编号系统上。

考虑到流感病毒不同毒株在演化过程中会发生插入或缺失突变，本脚本利用比对算法（PROBCONS 或 MUSCLE）进行全局比对，确保缺失位点用 `-` 精确对齐，并输出结构化的 CSV 文件，方便后续的统计分析、作图（如 bioRender 结构标注）或位点特异性研究。

* **参考 N1 序列**: H1N1 A/California/04/2009
* **参考 N2 序列**: H3N2 A/Aichi/2/1968

---

## 依赖环境 (Prerequisites)

1.  **Python 3.x**: 确保系统中已安装 Python 3。仅使用了 Python 标准库（`os`, `sys`, `subprocess`, `csv`, `argparse`, `tempfile`），无需使用 pip 安装额外的 Python 包。
2.  **序列比对软件 (Aligner)**: 必须在本地计算机或服务器上安装以下**其中之一**，并知道其可执行文件所在的目录路径：
    * [PROBCONS](http://probcons.stanford.edu/) (推荐用于高精度比对)
    * [MUSCLE](https://www.drive5.com/muscle/) (速度更快)

---

## 输入文件格式 (Input File Format)

工具通过读取一个纯文本配置文件（例如 `PR8.txt`）来执行任务。该文件**必须严格包含三行非空内容**：

* **第一行**: 指定比对软件的路径。
    * 格式: `probconspath /你的/可执行文件/所在目录/路径` (或者用 `musclepath`)
* **第二行**: 指定输入的 NA 氨基酸序列（请使用单字母简写）。
    * 格式: `na_sequence MNPNQKITTIG...` (支持大写或小写，脚本会自动转大写)
* **第三行**: 指定需要输出的氨基酸位点。
    * 如果需要输出全序列: `sites all`
    * 如果只需输出特定位点（空格分隔）: `sites 1 5 10 15 274`

### 示例文件 (`PR8.txt`)
```text
probconspath /home/ubuntu/anaconda3/envs/name/bin
na_sequence MNPNQKITTIGSICLVVGLISLILQIGNIISIWISHSIQTGSQNHTGICNQNIITYKNSTWVKDTTSVILTGNSSLCPIRGWAIYSKDNSIRIGSKGDVFVIREPFISCSHLECRTFFLTQGALLNDKHSNGTVKDRSPYRALMSCPVGEAPSPYNSRFESVAWSASACHDGMGWLTIGISGPDNGAVAVLKYNGIITETIKSWRKKILRTQESECACVNGSCFTIMTDGPSDGLASYKIFKIEKGKVTKSIELNAPNSHYEECSCYPDTGKVMCVCRDNWHGSNRPWVSFDQNLDYQIGYICSGVFGDNPRPEDGTGSCGPVYVDGANGVKGFSYRYGNGVWIGRTKSHSSRHGFEMIWDPNGWTETDSKFSVRQDVVAMTDWSGYSGSFVQHPELTGLDCMRPCFWVELIRGRPKEKTIWTSASSISFCGVNSDTVDWSWPDGAELPFSIDK
sites all