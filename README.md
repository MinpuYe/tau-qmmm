# GSK3β–Tau Ser396 · QM/MM 标注板

在线站点：<https://minpuye.github.io/tau-qmmm/>

本仓库是紫色标注板（豆包托管版 app_17jvzmt5rnh）的多文件版本，用来解除单文件 20 MiB 上限：图片、PDF 全部作为独立文件加载，不再 base64 内嵌。

## 结构

    index.html      单页入口（约 2 MB，纯文本 + 相对路径）
    assets/         结构图、八态机制图、切点图、论文页面预览 page_01-18.png（4x 缩放）
    papers/         manuscript.pdf（18 页矢量原稿）＋ 四篇同类工作出版社 PDF

## 更新方式

1. 本机重新构建：多文件版 PAGES_BUILD=1 PUBLIC_BUILD=1 python build_annotate_html.py；单文件版 PUBLIC_BUILD=1 python build_annotate_html.py
2. git add -A && git commit -m "..." && git push，GitHub Pages 约 1 分钟自动重建。

## 体积与限制

- 站点总量约 33 MB，单文件最大 4.8 MB（papers/Chakraborty_PNAS2025.pdf）。
- GitHub Pages 免费额度：发布站点 1 GB、单文件 100 MB、带宽 100 GB/月；单次提交超过 50 MB 的文件会给出警告。
- 所有数值口径以 papers/manuscript.pdf 为准。

仅供作者本人研读与投稿准备，文献全文不随投稿材料外发。