# PBT-Screen Studio

> **Multimodal Emerging Pollutant PBT Screening, Interactive 2D/3D Molecular Workbench & Provenance Audit Platform**  
> **基于多模态算法的新污染物 PBT 性质筛查、交互式 2D/3D 工作台与来源覆域审计平台**

**Live Online Demo / 在线访问：** [https://lokeryearn.github.io/pbt-screen-studio/](https://lokeryearn.github.io/pbt-screen-studio/)

---

## Highlights / 核心特性

- **Single-Molecule 2D/3D Workbench（单分子交互工作台）**
  - Paste any organic **SMILES**, **CAS**, or **NORMAN S127 ID** (or build structures via the built-in **2D Fragment Sketcher**) for instant PBT screening.
  - Interactive **3D ball-and-stick viewport** (drag-to-rotate, scroll-to-zoom, atom hover inspection, toggleable **SHAP heat-zone halos**) paired with a macrocycle-aware **2D structural viewer** (supports large natural products such as 17-membered macrocyclic rifaximin and 12-membered HBCD).
  - Real-time probability gauge (`θ̄ = 0.581`), 6-axis physicochemical radar, local SHAP attribution waterfall, applicability domain (`AD ≥ 0.30`), threshold distance (`|p − 0.581|`), and Ring-F dual-class coverage check.
- **5-Stage Batch Screening Pipeline（批量筛查流水线）**
  - Drag-and-drop `.xlsx` / `.csv` (plus `.sdf` with local RDKit backend) up to 200 compounds per batch.
  - One-click transfer of batch results into the interactive Chemical Space Explorer or export to CSV / Excel / SDF.
- **Synchronized Chemical Space Explorer（帕累托化学空间联动探索）**
  - Interactive risk vs. structural support scatter plot over **919 evaluable NORMAN S127 liquid crystal monomers** (or your uploaded batch) with **Pareto frontier** highlighting, **Murcko scaffold decomposition**, Ring-F coverage mode, and synchronized compound inspector.
- **Provenance Audit & Follow-Up Dashboard（v5 标签溯源审计与延伸研究）**
  - Interactive benchmarks comparing CatBoost, D-MPNN, SMILES Transformer, Anchored Gate, and EPA EPI Web Suite rule proxy across primary filtered (`n = 1,087`) and regulatory A1 (`n = 35`) cohorts, reciprocal source controls, equal-workload error triage, Su (2019) Top-50 analysis, Canadian DSL transfer, and global OOF SHAP.
- **Zero-Install · Bilingual · Light & Dark Mode（零安装 · 中英双语 · 浅色/暗黑模式）**
  - Zero external CDN dependencies—runs 100% client-side on GitHub Pages or local `file://` via an embedded **95-tree GBDT engine** trained leak-free on the frozen 4,800 development set.
  - Seamlessly upgrades to the local Python 5-seed × 5-fold frozen multimodal ensemble + RDKit (`ETKDGv3 + MMFF94` 3D & Schrödinger CoordGen 2D) when the local backend is running on `http://127.0.0.1:8765`.

---

## Verified Benchmark Summary / 模型性能摘要

| Engine / Model | Primary Filtered Test (`n = 1,087`) | Key Notes |
| :--- | :---: | :--- |
| **Frozen 5×5 CatBoost / Anchored Gate** *(Local Backend)* | **AUROC 0.982** | 5 seeds × 5 folds (`CatBoost + D-MPNN + SMILES Transformer`), 25-model native SHAP |
| **Embedded Browser 95-Tree GBDT** *(GitHub Pages Online)* | **AUROC 0.9763 · MCC 0.8640** | Pure JavaScript organic SMILES parser + 177-feature extractor, zero Python install |
| **EPA EPI Web Suite Rule Proxy** *(Zero-Fit Baseline)* | AUROC 0.964 (A1: 0.659) | Fixed-rule comparison baseline |

- **Frozen Decision Cutoff:** `θ̄ = 0.581` (`0.80` is a manual review-tier cutoff only)
- **Applicability Domain:** Nearest development Tanimoto similarity `AD ≥ 0.30`
- **Error-Triage Ranking:** Threshold distance `|p − 0.581|` detects **50/62** errors vs. **30/62** by reliability-flag union at matched 224-compound workload

---

## Repository Structure / 目录结构

```text
.
├── index.html                # Studio SPA entry (4 views + 2D Sketcher & API modals)
├── styles.css                # Light & Dark scientific laboratory theme
├── app.js                    # Workbench, Pipeline, Pareto Explorer, Audit charts & ZH/EN i18n
├── browser_smiles_engine.js  # Pure-JS organic SMILES parser, 177-dim features, macrocycle 2D SVG & atom SHAP
├── mol3d_viewer.js           # Zero-CDN 3D Canvas molecular viewer & 2D pollutant fragment sketcher
├── data/
│   ├── pbt_v5_bundle.js      # Frozen S127 (919) predictions, Ring-F audit & v5 benchmark tables
│   └── browser_gbdt.js       # Compact 95-tree offline GBDT model (103 KB)
└── .nojekyll                 # Static GitHub Pages marker
```

---

## Scientific Scope Disclaimer / 科学使用声明

> **Research screening and prioritization only — not a regulatory PBT/vPvB determination.**  
> Scores and review tiers organize endpoint-specific persistence (P), bioaccumulation (B), and toxicity (T) evidence verification; they do not assign official regulatory PBT status.
