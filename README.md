# PBT-Screen Studio — GitHub Pages 静态发布包

本目录为纯静态零后端版本，包含：
- **919 条 NORMAN S127 冻结预测 + 环氟覆域清单 + v5 审计全套看板**
- **纯浏览器有机 SMILES 解析器 + 2D/3D 交互分子视口 + 95 树 GBDT 实时预测模型（主测试集 n=1,087 实测 AUROC 0.9763）**
- **浏览器原生 `.xlsx` / `.csv` 批量上传解析、ParetoMol 化学空间联动探索与浅色/暗黑模式切换**

## 3 步免费上线公网访问（GitHub Pages）
1. 在 GitHub 新建一个公开仓库（例如 `pbt-screen-studio`）。
2. 将本文件夹内的全部文件（含 `.nojekyll`、`index.html`、`data/` 等）上传推送到仓库 `main` 分支根目录。
3. 打开仓库 `Settings → Pages → Branch` 选择 `main / (root)` 点击 `Save`，约 1 分钟后即可获得永久公网链接 `https://<你的用户名>.github.io/pbt-screen-studio/`。

> 如需使用完整 5 种子 × 5 折深度集成（CatBoost + D-MPNN + SMILES Transformer + Anchored Gate）与 RDKit ETKDGv3 3D 构象，在本地运行主包内的 `启动PBT演示网页.command`，浏览器访问的公网页面也会自动通过 localhost 跨域升级为完整 5×5 模型。
