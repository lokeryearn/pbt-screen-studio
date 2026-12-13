(() => {
  "use strict";

  const DATA = window.PBT_V5_DATA;
  if (!DATA) {
    document.body.innerHTML = "<p style='padding:24px;color:#c52222;'>Error: data/pbt_v5_bundle.js not loaded.</p>";
    return;
  }

  const HAS_BROWSER_ENGINE = !!(window.PBTBrowserEngine && window.PBT_BROWSER_GBDT);
  const HAS_MOL3D = !!window.PBTMol3D;

  const state = {
    lang: "zh",
    theme: "light",
    apiBase: "",
    liveAvailable: false,
    liveLoaded: false,
    rdkitAvailable: false,
    serverConnected: false,
    active3DViewer: null,
    currentSmiles: "",
    currentSvg2d: null,
    currentAtomShap: null,
    currentViewportMode: "3d",
    currentDetailPane: "",
    lastViewCtx: null, // { kind, payload }
    // Batch Pipeline
    pendingBatchRecords: [],
    batchFilename: "",
    batchValid: [],
    batchInvalid: [],
    batchSha: "d7e2353fcdfd",
    // ParetoMol Chemical Space
    spaceDataset: "s127", // "s127" | "batch"
    minGate: 0.0,
    minAd: 0.0,
    ringFOnly: false,
    flagFreeOnly: false,
    showPareto: true,
    selectedScaffold: null,
    selectedCompound: null,
    scatterMode: "tier",
    s127Search: "",
    s127Sort: "rrank",
    s127Page: 1,
    s127PageSize: 12,
    // Audit
    benchMetric: "auroc",
  };

  const apiUrl = (path) => `${state.apiBase}${path}`;
  const $ = (s) => document.querySelector(s);
  const $$ = (s) => Array.from(document.querySelectorAll(s));
  const t = (zh, en) => (state.lang === "zh" ? zh : en);
  const esc = (s) => String(s ?? "").replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
  const fmt = (v, d = 3) => (v === null || v === undefined || v === "" || Number.isNaN(Number(v)) ? "—" : Number(v).toFixed(d));
  const pct = (v) => (v === null || v === undefined || v === "" ? "—" : (Number(v) * 100).toFixed(1) + "%");
  const isDark = () => state.theme === "dark";

  // Canvas 2D colors (read dynamically on redraw)
  const cInk = () => (isDark() ? "#e8f3f6" : "#0f242d");
  const cInk2 = () => (isDark() ? "#a8c0ca" : "#415b67");
  const cInk3 = () => (isDark() ? "#7693a0" : "#6c8490");
  const cGrid = () => (isDark() ? "#1d3540" : "#e5eef1");
  const cPri = () => (isDark() ? "#2dd4bf" : "#0e5a6d");
  const cTeal = () => (isDark() ? "#14b8a6" : "#0d9488");
  const cRed = () => (isDark() ? "#f87171" : "#c52222");

  // CSS Variable tokens for inline SVGs (auto-adapt instantaneously to Light/Dark theme!)
  const vInk = "var(--ink)";
  const vInk2 = "var(--ink-2)";
  const vInk3 = "var(--ink-3)";
  const vGrid = "var(--line)";
  const vPri = "var(--primary)";
  const vTeal = "var(--teal)";
  const vRed = "var(--crimson)";
  const vAmber = "var(--amber)";
  const vSurf = "var(--surface)";

  const I18N = {
    zh: {
      page_title: "PBT-Screen Studio · 新污染物 PBT 多表征筛查与化学空间审计平台",
      nav_workbench: "单分子工作台", nav_pipeline: "批量流水线", nav_space: "S127 化学空间", nav_audit: "溯源审计",
      tip_theme: "浅色 / 暗黑切换", tip_backend: "点击重新检测本地推理服务",
      status_checking: "检测引擎…", status_live: "5×5 完整模型就绪", status_warming: "5×5 模型预热中…", status_offline: "浏览器实时引擎就绪",
      ph_smiles: "输入任意 SMILES、CAS 编号或 S127 编号，例如 CCO、c1ccc(Cl)cc1Cl、S127-69",
      btn_draw: "速绘结构", btn_predict: "开始预测", btn_clear: "清空", lbl_examples: "示例",
      main_warning: "研究筛查专用 · 非监管 PBT 认定", mc_btn: "模型卡与边界 ▾",
      mc_ver_k: "冻结版本", mc_arch_k: "三表征架构",
      mc_arch_v: "CatBoost + D-MPNN + SMILES Transformer → Anchored Gate (5×5)",
      mc_off_k: "离线兜底引擎", mc_off_v: "纯浏览器 95 树 GBDT（4,800 开发集训练 · 主集 AUROC 0.9763）",
      mc_bnd_k: "核心边界", mc_bnd_v: "θ̄ = 0.581 · AD ≥ 0.30 · |p−0.581| 检错排序 · Ring-F 双类覆域",
      pipe_title: "批量筛查流水线（.xlsx / .csv / .sdf）",
      pipe_sub: "借鉴 GNPS2 模块化工作流：支持拖拽上传至多 200 条分子，实时分阶段推理并一键送入化学空间探索或导出三表 Excel / SDF。",
      btn_dl_tpl: "下载 Excel 模板", btn_sample_batch: "载入 12 条示例",
      drop_title: "点击或拖拽上传 .xlsx / .csv / .sdf", drop_sub: "≤ 10 MB · ≤ 200 条 · 自动识别 SMILES 列",
      step_1: "分子标准化", step_2: "集成模型推理", step_3: "AD 与环氟审计", step_4: "局部可解释归因", step_5: "多格式报告封装",
      pipe_wait: "等待载入分子清单…",
      pipe_snap_ready: "Model: PBT-current-primary-20260904 · SHA-256: d7e2353fcdfd · 就绪",
      btn_run_batch: "启动流水线推理", btn_dl_xlsx: "⬇ 下载 Excel (.xlsx)", btn_dl_sdf: "⬇ 导出 SDF",
      btn_dl_csv: "导出 CSV", btn_send_pareto: "在化学空间探索 →",
      pipe_preview_t: "输入预览", pipe_preview_sub: "展示前 8 条校验预览",
      pipe_res_t: "批量预测结果", pipe_res_sub: "点击任意行可在工作台查看 3D 构象与 SHAP",
      arch_title: "双引擎透明协同架构（Dual-Engine Architecture）",
      arch_badge: "零安装离线兜底 ↔ 本地 5×5 自动升级",
      arch_off_t: "零安装纯浏览器引擎（GitHub Pages / file://）",
      arch_off_1: "有机 SMILES 图解析", arch_off_2: "2D/3D Canvas 视口", arch_off_3: "纯离线 GBDT (AUROC 0.976)", arch_off_4: "客户端 .xlsx/.csv 解析",
      arch_bridge: "Localhost / SSE 自动升级",
      arch_live_t: "本地高精度后端引擎（Python + RDKit + PyTorch）",
      arch_live_1: "5 阶段 SSE 异步队列", arch_live_2: "RDKit ETKDGv3 3D", arch_live_3: "5×5 冻结深度集成", arch_live_4: "25 模型原生 SHAP + .xlsx/.sdf",
      ds_batch: "我的批量清单",
      sp_filter_t: "筛选与帕累托前沿", sp_ringf_only: "仅环氟 (Ring-F Only)", sp_flag_free: "仅无警示 (Flag-Free)",
      sp_show_pareto: "高亮帕累托前沿", sp_murcko_t: "Murcko 骨架分解", sp_clear: "清除", sp_reset: "重置全部筛选",
      sp_chart_t: "化学空间：风险–结构支持度映射", sp_chart_sub: "悬停查看分子简图 · 点击联动右侧检查器",
      sp_mode_tier: "审查分层", sp_mode_ringf: "环氟覆域", sp_insp_t: "联动分子检查器",
      s127_tbl_t: "联动筛选化合物清单", ph_search: "搜索 ID / 缩写 / CAS / SMILES…",
      sort_rrank: "优先序", sort_gate: "概率 ↓", sort_tdist: "|p−0.581| ↑", sort_sim: "相似度 ↑",
      btn_export_filt: "导出筛选 CSV", btn_prev: "← 上一页", btn_next: "下一页 →",
      c8_t: "8 个冻结代表性案例（Table S11）", c8_sub: "点击任意卡片直达 3D 工作台并展开 P / B / T 证据账目",
      res_h1: "v5 标签溯源审计与 10 项后续延伸研究",
      res_sub: "Label provenance and chemical reference coverage in PBT screening · 全部指标与投稿包 v5 逐格一致",
      au_bench_t: "去重主集（n=1,087）与监管 A1（n=35）模型对照",
      au_bench_s: "含 EPA 当前 EPI Web Suite 无拟合固定规则代理（AUROC 0.964 / 0.659）",
      au_src_t: "对称来源对照与近似匹配（200 拟合）", au_src_s: "Strempel 跨来源泛化 0.993 → 0.886（匹配后 0.901）",
      au_wl_t: "等工作量检错：阈值距离 vs 警示并集", au_wl_s: "同等 224 条工作量下检出 50/62 vs 30/62",
      au_su_t: "Su (2019) Top-50 与分层随机对照", au_su_s: "优先序命中 37/50，位于分层随机区间 30–38 内",
      au_dsl_t: "加拿大 DSL 正向（n=1,571）与反向迁移", au_dsl_s: "正向 0.808–0.857；反向至 ECHA A1 为 0.630",
      au_shap_t: "全局 OOF SHAP Top-15 特征贡献", au_shap_s: "LogP 与卤素数稳居前二（Spearman 0.978–0.990）",
      au_sim_t: "相似度分层 MCC（CatBoost vs kNN）", au_sim_s: "低相似度（<0.30，n=80）仅含 3 条监管 A1",
      au_fup_t: "延伸探索：跨模态、独立端点与实验条件先导",
      au_fup_s: "如实区分正向信号（实验浓度+时长使 BCF RMSE 降 24.8%–34.2%）与受配对样本限制的阴性探索",
      foot_left: "PBT-Screen Studio · 新污染物 PBT 多表征筛查与来源覆域审计平台",
      sk_title: "常见污染物骨架速绘器（2D Sketcher）", ph_sketcher: "点击右侧骨架或直接编辑 SMILES…",
      sk_undo: "撤销", sk_del_atom: "删去选中",
      sk_frags_t: "一键载入核心骨架 / 典型污染物", btn_cancel: "取消", sk_apply: "载入并立即预测 →",
      api_title: "本地 REST API & 自动化调用示例",
      api_sub: "启动本地服务（http://127.0.0.1:8765）后，可直接通过 HTTP 接口集成到脚本、工作流或电子实验记录本。",
      api_curl_t: "cURL · 单分子 5×5 推理 + 3D 构象", api_py_t: "Python · 批量流水线与 SSE 进度流", btn_copy: "复制",
    },
    en: {
      page_title: "PBT-Screen Studio · Multimodal Pollutant Screening & Chemical Space Audit",
      nav_workbench: "Workbench", nav_pipeline: "Batch Pipeline", nav_space: "Chemical Space", nav_audit: "Provenance Audit",
      tip_theme: "Toggle Light / Dark Mode", tip_backend: "Click to re-check local inference engine",
      status_checking: "Checking…", status_live: "Live 5×5 Ensemble", status_warming: "Warming 5×5…", status_offline: "Browser Engine Ready",
      ph_smiles: "Enter any SMILES, CAS, or S127 ID (e.g., CCO, c1ccc(Cl)cc1Cl, S127-69)",
      btn_draw: "Draw 2D", btn_predict: "Predict", btn_clear: "Clear", lbl_examples: "Examples",
      main_warning: "Research screening only · Not regulatory PBT", mc_btn: "Model Card ▾",
      mc_ver_k: "Frozen Release", mc_arch_k: "Multimodal Stack",
      mc_arch_v: "CatBoost + D-MPNN + SMILES Transformer → Anchored Gate (5×5)",
      mc_off_k: "Offline Fallback", mc_off_v: "Pure-browser 95-tree GBDT (4,800 dev set · Primary AUROC 0.9763)",
      mc_bnd_k: "Boundaries", mc_bnd_v: "θ̄ = 0.581 · AD ≥ 0.30 · |p−0.581| error triage · Ring-F dual-class coverage",
      pipe_title: "Batch Screening Pipeline (.xlsx / .csv / .sdf)",
      pipe_sub: "GNPS2-inspired 5-stage workflow: upload up to 200 molecules for staged inference, Pareto exploration, and Excel/SDF export.",
      btn_dl_tpl: "Excel Template", btn_sample_batch: "Load 12 Samples",
      drop_title: "Drop or select .xlsx / .csv / .sdf", drop_sub: "≤ 10 MB · ≤ 200 rows · Auto-detects SMILES",
      step_1: "Standardize", step_2: "Ensemble Run", step_3: "AD & Ring-F", step_4: "Local SHAP", step_5: "Report Pack",
      pipe_wait: "Waiting for molecular batch…",
      pipe_snap_ready: "Model: PBT-current-primary-20260904 · SHA-256: d7e2353fcdfd · Ready",
      btn_run_batch: "Run Pipeline", btn_dl_xlsx: "⬇ Download Excel (.xlsx)", btn_dl_sdf: "⬇ Export SDF",
      btn_dl_csv: "Export CSV", btn_send_pareto: "Explore in Chemical Space →",
      pipe_preview_t: "Input Preview", pipe_preview_sub: "Showing first 8 validated rows",
      pipe_res_t: "Batch Screening Results", pipe_res_sub: "Click any row to inspect 3D conformer & SHAP in Workbench",
      arch_title: "Dual-Engine Transparent Architecture",
      arch_badge: "Zero-Install Offline ↔ Local 5×5 Auto-Upgrade",
      arch_off_t: "Zero-Install Browser Engine (GitHub Pages / file://)",
      arch_off_1: "Organic SMILES Graph Parser", arch_off_2: "2D/3D Canvas Viewport", arch_off_3: "Offline GBDT (AUROC 0.976)", arch_off_4: "Client .xlsx/.csv Parser",
      arch_bridge: "Localhost / SSE Auto-Upgrade",
      arch_live_t: "Local High-Precision Backend (Python + RDKit + PyTorch)",
      arch_live_1: "5-Stage SSE Async Queue", arch_live_2: "RDKit ETKDGv3 3D", arch_live_3: "5×5 Frozen Ensemble", arch_live_4: "25-Model Native SHAP + .xlsx/.sdf",
      ds_batch: "My Batch Upload",
      sp_filter_t: "Filters & Pareto Frontier", sp_ringf_only: "Ring-F Only", sp_flag_free: "Flag-Free Only",
      sp_show_pareto: "Highlight Pareto Frontier", sp_murcko_t: "Murcko Scaffolds", sp_clear: "Clear", sp_reset: "Reset All Filters",
      sp_chart_t: "Chemical Space: Risk vs. Structural Support", sp_chart_sub: "Hover for 2D preview · Click to sync Inspector",
      sp_mode_tier: "Review Tiers", sp_mode_ringf: "Ring-F Coverage", sp_insp_t: "Synchronized Inspector",
      s127_tbl_t: "Synchronized Compound Table", ph_search: "Search ID / Abbr / CAS / SMILES…",
      sort_rrank: "Priority Rank", sort_gate: "Score ↓", sort_tdist: "|p−0.581| ↑", sort_sim: "Similarity ↑",
      btn_export_filt: "Export Filtered CSV", btn_prev: "← Prev", btn_next: "Next →",
      c8_t: "8 Frozen Representative Cases (Table S11)", c8_sub: "Click any card to open in 3D Workbench with P / B / T evidence ledger",
      res_h1: "v5 Provenance Audit & Follow-Up Studies",
      res_sub: "Label provenance and chemical reference coverage in PBT screening · Exact v5 verified outputs",
      au_bench_t: "Primary Filtered (n=1,087) vs. Regulatory A1 (n=35) Benchmarks",
      au_bench_s: "Includes zero-fit EPA EPI Web Suite rule proxy (AUROC 0.964 / 0.659)",
      au_src_t: "Reciprocal Source Controls & Matched Fits (200 Fits)", au_src_s: "Strempel cross-source drop 0.993 → 0.886 (0.901 matched)",
      au_wl_t: "Equal-Workload Error Triage: |p−0.581| vs. Flag Union", au_wl_s: "50/62 vs. 30/62 errors found at matched 224-compound workload",
      au_su_t: "Su (2019) Top-50 vs. Stratified Random Null", au_su_s: "Priority hits 37/50, within stratified random interval 30–38",
      au_dsl_t: "Canadian DSL Forward (n=1,571) & Reverse Transfer", au_dsl_s: "Forward 0.808–0.857; Reverse to ECHA A1 drops to 0.630",
      au_shap_t: "Global OOF SHAP Top-15 Feature Contributions", au_shap_s: "LogP and NumHalogens lead consistently (Spearman 0.978–0.990)",
      au_sim_t: "Similarity-Stratified MCC (CatBoost vs. kNN)", au_sim_s: "Low-similarity stratum (<0.30, n=80) holds only 3 A1 compounds",
      au_fup_t: "Follow-Up Extensions: Cross-Modal, Single-Endpoint & Conditions",
      au_fup_s: "Separates positive pilot (conc. + duration cuts BCF RMSE 24.8%–34.2%) from sparse-pairing null runs",
      foot_left: "PBT-Screen Studio · Multimodal Pollutant Screening & Provenance Audit",
      sk_title: "Pollutant Scaffold Sketcher (2D Sketcher)", ph_sketcher: "Pick a scaffold on the right or edit SMILES…",
      sk_undo: "Undo", sk_del_atom: "Remove Site",
      sk_frags_t: "Quick-Load Core Scaffolds / Pollutants", btn_cancel: "Cancel", sk_apply: "Load & Predict →",
      api_title: "Local REST API & Automation Examples",
      api_sub: "With the local server running (http://127.0.0.1:8765), call these HTTP endpoints from scripts, pipelines, or ELNs.",
      api_curl_t: "cURL · Single-Molecule 5×5 + 3D Conformer", api_py_t: "Python · Async Batch Pipeline + SSE Stream", btn_copy: "Copy",
    },
  };

  // Index S127 & Curated Cases
  const s127ById = new Map();
  const s127ByKey = new Map();
  const curatedById = new Map();
  DATA.curated_cases.forEach((c) => curatedById.set(c.id, c));
  DATA.s127.forEach((r) => {
    s127ById.set(r.id, r);
    s127ByKey.set(r.smi.trim(), r);
    s127ByKey.set(`s127-${r.id}`, r);
    s127ByKey.set(String(r.id), r);
    if (r.cas) {
      s127ByKey.set(r.cas.trim().toLowerCase(), r);
      s127ByKey.set(r.cas.trim().replace(/^0+/, "").toLowerCase(), r);
    }
    if (r.abbr) s127ByKey.set(r.abbr.trim().toLowerCase(), r);
  });

  const SCAFFOLD_NAMES = {
    "c1ccc(-c2ccccc2)cc1": ["联苯 (Biphenyl)", "Biphenyl"],
    "c1ccc(C2CCC(c3ccccc3)CC2)cc1": ["环己基联苯", "Cyclohexyl Biphenyl"],
    "c1ccc(C2CCCCC2)cc1": ["苯基环己烷", "Phenylcyclohexane"],
    "c1ccc(-c2ccc(C3CCCCC3)cc2)cc1": ["环己基联苯核", "Cyclohexyl Biphenyl Core"],
    "c1ccc(-c2ccc(-c3ccccc3)cc2)cc1": ["三联苯 (Terphenyl)", "Terphenyl"],
    "c1ccc(Oc2ccccc2)cc1": ["二苯醚 (Diphenyl ether)", "Diphenyl Ether"],
    "c1ccc(OC2CCCCC2)cc1": ["苯氧基环己烷", "Phenoxycyclohexane"],
    "c1ccc(C2CCC(C3CCCCC3)CC2)cc1": ["双环己基苯", "Bicyclohexyl Benzene"],
    "c1ccccc1": ["单苯环 (Benzene)", "Benzene"],
    "C1CCC(C2CCCCC2)CC1": ["双环己烷", "Bicyclohexyl"],
    "": ["无环结构 (Acyclic)", "Acyclic"],
  };
  function friendlyScaffold(scaf) {
    if (!scaf) return t("无环结构 (Acyclic)", "Acyclic");
    if (SCAFFOLD_NAMES[scaf]) return state.lang === "zh" ? SCAFFOLD_NAMES[scaf][0] : SCAFFOLD_NAMES[scaf][1];
    return scaf.length > 22 ? scaf.slice(0, 20) + "…" : scaf;
  }

  const FG_EN_MAP = {
    "卤素取代": "Halogenated", "芳香环": "Aromatic Ring", "羰基": "Carbonyl",
    "羧酸": "Carboxylic Acid", "酯": "Ester", "酰胺": "Amide", "磺酰基": "Sulfonyl",
    "羟基": "Hydroxyl", "胺": "Amine", "醚": "Ether", "硝基": "Nitro", "多氟/全氟碳链": "Poly/Perfluoro Chain",
  };
  function formatFgList(list) {
    if (!list || !list.length) return t("无预定义匹配", "None detected");
    if (state.lang === "zh") return list.join("、");
    return list.map((g) => FG_EN_MAP[g] || g).join(", ");
  }

  // ==================== THEME, LANGUAGE, NAVIGATION ====================
  function applyTheme(theme) {
    state.theme = theme === "dark" ? "dark" : "light";
    document.documentElement.dataset.theme = state.theme;
    try { localStorage.setItem("pbt_studio_theme", state.theme); } catch (_) {}
    $(".icon-sun").classList.toggle("hidden", isDark());
    $(".icon-moon").classList.toggle("hidden", !isDark());
    if ($("#tab-space").classList.contains("active")) drawSpaceScatter();
    if ($("#tab-audit").classList.contains("active")) renderResearchCharts();
  }

  function switchTab(tabId) {
    $$(".nav-tab").forEach((b) => b.classList.toggle("active", b.dataset.tab === tabId));
    $$(".view-panel").forEach((p) => p.classList.toggle("active", p.id === `tab-${tabId}`));
    if (tabId === "space") {
      renderSpaceAll();
      requestAnimationFrame(() => drawSpaceScatter());
    }
    if (tabId === "audit") renderResearchCharts();
  }

  function rerenderLastWorkbench() {
    if (!state.lastViewCtx) return;
    const { kind, payload } = state.lastViewCtx;
    if (kind === "live") showLiveResult(payload, true);
    else if (kind === "offline") showBrowserOfflineResult(payload, true);
    else if (kind === "s127") showS127Result(payload, true);
    else if (kind === "medoid") showMedoidResult(payload, true);
    else if (kind === "echa") showEchaResult(payload, true);
  }

  function applyLanguage() {
    const d = I18N[state.lang];
    document.documentElement.lang = state.lang === "zh" ? "zh-CN" : "en";
    document.title = d.page_title;
    $$("[data-i18n]").forEach((el) => { if (d[el.dataset.i18n]) el.textContent = d[el.dataset.i18n]; });
    $$("[data-i18n-placeholder]").forEach((el) => { if (d[el.dataset.i18nPlaceholder]) el.placeholder = d[el.dataset.i18nPlaceholder]; });
    $$("[data-i18n-title]").forEach((el) => { if (d[el.dataset.i18nTitle]) el.title = d[el.dataset.i18nTitle]; });
    $("#langToggleBtn").textContent = state.lang === "zh" ? "EN" : "中文";
    updateStatusBadge();
    renderPresets(state.activePresetKey || "");
    rerenderLastWorkbench();
    if (state.active3DViewer && state.active3DViewer.setLang) state.active3DViewer.setLang(state.lang);
    renderSketcherPalette();
    if (state.batchValid.length || state.batchInvalid.length) {
      renderBatchResultTable();
    }
    renderSpaceAll();
    renderCases8();
    renderResearchKpis();
    renderResearchCharts();
  }

  function updateStatusBadge() {
    const el = $("#backendStatus");
    const txt = el.querySelector(".status-text");
    if (state.liveAvailable) {
      el.className = "engine-pill live";
      txt.textContent = state.liveLoaded ? I18N[state.lang].status_live : I18N[state.lang].status_warming;
    } else if (HAS_BROWSER_ENGINE) {
      el.className = "engine-pill live";
      txt.textContent = I18N[state.lang].status_offline;
    } else {
      el.className = "engine-pill offline";
      txt.textContent = I18N[state.lang].status_offline;
    }
  }

  async function checkBackend() {
    const prevRdkit = state.rdkitAvailable;
    const bases = location.protocol === "file:" ? ["http://127.0.0.1:8765"] : [""];
    let ok = false;
    for (const base of bases) {
      try {
        const ctrl = new AbortController();
        const tm = setTimeout(() => ctrl.abort(), 1600);
        const resp = await fetch(`${base}/api/status`, { cache: "no-store", signal: ctrl.signal });
        clearTimeout(tm);
        if (resp.ok) {
          const j = await resp.json();
          state.apiBase = base;
          state.serverConnected = true;
          state.liveAvailable = !!j.live_available;
          state.liveLoaded = !!j.live_loaded;
          state.rdkitAvailable = !!j.rdkit_available;
          ok = true;
          break;
        }
      } catch (_) {}
    }
    if (!ok) {
      state.serverConnected = false;
      state.liveAvailable = false;
      state.liveLoaded = false;
    }
    updateStatusBadge();
    if (!prevRdkit && state.rdkitAvailable && state.currentSmiles && $("#studio3DCanvas")) {
      mountStudioViewport(state.currentSmiles, state.currentSvg2d, state.currentAtomShap);
    }
    if (state.liveAvailable && !state.liveLoaded) setTimeout(checkBackend, 2500);
  }

  function downloadCsv(filename, rows) {
    if (!rows.length) return;
    const keys = Object.keys(rows[0]);
    const lines = [keys.join(",")];
    rows.forEach((r) => lines.push(keys.map((k) => `"${String(r[k] ?? "").replace(/"/g, '""')}"`).join(",")));
    const blob = new Blob(["\uFEFF" + lines.join("\n")], { type: "text/csv;charset=utf-8;" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = filename;
    a.click();
    URL.revokeObjectURL(a.href);
  }

  function downloadTemplateExcel() {
    if (state.serverConnected) {
      const a = document.createElement("a");
      a.href = apiUrl(`/api/template?lang=${state.lang}`);
      a.download = "PBT_screening_template.xlsx";
      a.click();
      return;
    }
    downloadCsv("PBT_screening_template.csv", [
      { ID: "Example_1", SMILES: "CCO", Name: "Ethanol" },
      { ID: "Example_2", SMILES: DATA.echa_case.smiles, Name: "ECHA CAS 67905-17-3" },
      { ID: "Example_3", SMILES: s127ById.get(69).smi, Name: "S127-69 Ring-F LCM" },
    ]);
  }

  // ==================== VISUAL CHARTS FOR WORKBENCH (CSS-Var Theme-Proof!) ====================
  function renderArcGaugeSvg(prob) {
    const p = Math.max(0, Math.min(1, Number(prob) || 0));
    const cx = 92, cy = 88, r = 68;
    const arcLen = Math.PI * r;
    const dashOffset = arcLen * (1 - p);
    const col = p >= 0.80 ? vRed : p >= 0.581 ? vAmber : vTeal;
    const thRad = Math.PI * (1 - 0.581);
    const tx1 = cx + (r - 10) * Math.cos(thRad), ty1 = cy - (r - 10) * Math.sin(thRad);
    const tx2 = cx + (r + 10) * Math.cos(thRad), ty2 = cy - (r + 10) * Math.sin(thRad);
    return `<svg viewBox="0 0 184 114" role="img" aria-label="PBT Probability Gauge">
      <path d="M ${cx - r} ${cy} A ${r} ${r} 0 0 1 ${cx + r} ${cy}" fill="none" stroke="${vGrid}" stroke-width="13" stroke-linecap="round"/>
      <path d="M ${cx - r} ${cy} A ${r} ${r} 0 0 1 ${cx + r} ${cy}" fill="none" stroke="${col}" stroke-width="13" stroke-linecap="round"
            stroke-dasharray="${arcLen.toFixed(1)}" stroke-dashoffset="${dashOffset.toFixed(1)}"/>
      <line x1="${tx1.toFixed(1)}" y1="${ty1.toFixed(1)}" x2="${tx2.toFixed(1)}" y2="${ty2.toFixed(1)}" stroke="${vInk}" stroke-width="2.2"/>
      <text x="${cx}" y="${cy - 12}" text-anchor="middle" font-size="26" font-weight="800" font-family="ui-monospace, monospace" fill="${col}">${(p * 100).toFixed(1)}%</text>
      <text x="${cx}" y="${cy + 8}" text-anchor="middle" font-size="11" font-weight="600" fill="${vInk2}">${t("PBT 筛查概率", "PBT Score")}</text>
      <text x="18" y="106" font-size="9.5" font-family="monospace" fill="${vInk3}">0%</text>
      <text x="${cx}" y="106" text-anchor="middle" font-size="9.5" font-family="monospace" fill="${vInk2}">θ=58.1%</text>
      <text x="166" y="106" text-anchor="end" font-size="9.5" font-family="monospace" fill="${vInk3}">100%</text>
    </svg>`;
  }

  function renderRadarSvg(desc, adSim) {
    const d = desc || {};
    const clamp = (v) => Math.max(0.05, Math.min(1.0, v));
    const axes = [
      { lbl: "LogP", v: clamp(((d.LogP ?? 3) + 1) / 9), raw: fmt(d.LogP, 2) },
      { lbl: "MW", v: clamp((d.MolWt ?? 250) / 600), raw: fmt(d.MolWt, 0) },
      { lbl: "Halogens", v: clamp((d.NumHalogens ?? 0) / 10), raw: String(Math.round(d.NumHalogens ?? 0)) },
      { lbl: "TPSA", v: clamp((d.TPSA ?? 20) / 140), raw: fmt(d.TPSA, 1) },
      { lbl: "Arom", v: clamp((d.NumAromaticRings ?? 0) / 4), raw: String(Math.round(d.NumAromaticRings ?? 0)) },
      { lbl: "AD-Sim", v: clamp(adSim ?? 0.5), raw: fmt(adSim, 2) },
    ];
    const cx = 118, cy = 92, R = 64, n = axes.length;
    const pt = (i, r) => {
      const ang = (Math.PI * 2 * i) / n - Math.PI / 2;
      return [cx + r * Math.cos(ang), cy + r * Math.sin(ang)];
    };
    let grid = "";
    [0.25, 0.5, 0.75, 1.0].forEach((lvl) => {
      const pts = axes.map((_, i) => pt(i, R * lvl).map((z) => z.toFixed(1)).join(",")).join(" ");
      grid += `<polygon points="${pts}" fill="none" stroke="${vGrid}" stroke-width="1"/>`;
    });
    axes.forEach((a, i) => {
      const [x2, y2] = pt(i, R);
      const [lx, ly] = pt(i, R + 17);
      grid += `<line x1="${cx}" y1="${cy}" x2="${x2.toFixed(1)}" y2="${y2.toFixed(1)}" stroke="${vGrid}" stroke-width="1"/>
               <text x="${lx.toFixed(1)}" y="${(ly + 3).toFixed(1)}" text-anchor="middle" font-size="10.2" font-weight="700" fill="${vInk2}">${a.lbl}</text>`;
    });
    const refVals = [0.68, 0.58, 0.45, 0.18, 0.50, 0.30];
    const refPts = refVals.map((v, i) => pt(i, R * v).map((z) => z.toFixed(1)).join(",")).join(" ");
    const dataPts = axes.map((a, i) => pt(i, R * a.v).map((z) => z.toFixed(1)).join(",")).join(" ");
    const dots = axes.map((a, i) => {
      const [px, py] = pt(i, R * a.v);
      return `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="3.4" fill="${vTeal}" stroke="${vSurf}" stroke-width="1.3"><title>${a.lbl}: ${a.raw}</title></circle>`;
    }).join("");
    return `<svg viewBox="0 0 236 184" role="img" aria-label="Physicochemical Radar">
      ${grid}
      <polygon points="${refPts}" fill="rgba(217,119,6,0.10)" stroke="${vAmber}" stroke-opacity="0.6" stroke-width="1.1" stroke-dasharray="3,2"/>
      <polygon points="${dataPts}" fill="rgba(20,184,166,0.22)" stroke="${vTeal}" stroke-width="2"/>
      ${dots}
    </svg>`;
  }

  function renderBranchBarSvg(items) {
    const w = 720, rowH = 29, padL = 172, padR = 118, padT = 8, padB = 24;
    const h = padT + items.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + Math.max(0, Math.min(1, v)) * pw;
    let bars = "";
    items.forEach((it, i) => {
      const y = padT + i * rowH, bw = Math.max(2, it.v * pw);
      const col = it.accent ? vPri : (it.fusion ? vTeal : "#6ba6b8");
      bars += `<text x="${padL - 9}" y="${y + 17}" text-anchor="end" font-size="11.8" fill="${it.accent ? vInk : vInk2}" font-weight="${it.accent ? "700" : "500"}">${esc(it.label)}</text>
        <rect x="${padL}" y="${y + 5}" width="${pw}" height="16" rx="5" fill="${vGrid}"/>
        <rect x="${padL}" y="${y + 5}" width="${bw}" height="16" rx="5" fill="${col}"/>
        <text x="${padL + bw + 7}" y="${y + 17}" font-size="11.5" font-family="monospace" font-weight="${it.accent ? "700" : "500"}" fill="${vInk}">${(it.v * 100).toFixed(1)}% (${it.v.toFixed(3)})</text>`;
    });
    return `<svg viewBox="0 0 ${w} ${h}">${bars}
      <line x1="${x(0.581)}" y1="${padT}" x2="${x(0.581)}" y2="${h - padB}" stroke="${vInk}" stroke-width="1.3" stroke-dasharray="3,3"/>
      <text x="${x(0.581)}" y="${h - 6}" text-anchor="middle" font-size="10" font-family="monospace" fill="${vInk}">θ=0.581</text>
      <line x1="${x(0.80)}" y1="${padT}" x2="${x(0.80)}" y2="${h - padB}" stroke="${vAmber}" stroke-width="1.2" stroke-dasharray="3,3"/>
      <text x="${x(0.80)}" y="${h - 6}" text-anchor="middle" font-size="10" font-family="monospace" fill="${vAmber}">0.80</text>
    </svg>`;
  }

  function renderShapSvg(shapList) {
    if (!shapList || !shapList.length) return `<p class="muted-text" style="padding:10px;">${t("无显著局部偏离特征。", "No significant local feature deviations.")}</p>`;
    // Symmetric left/right value gutters (60px each) guarantee negative values like -0.647 NEVER collide with feature names!
    const w = 640, rowH = 26, padL = 136, padR = 14, padT = 8, padB = 24;
    const h = padT + shapList.length * rowH + padB, pw = w - padL - padR;
    const maxAbs = Math.max(0.18, ...shapList.map((s) => Math.abs(s.shap)));
    const midX = padL + pw / 2;
    const halfW = Math.max(40, pw / 2 - 60);
    let body = `<line x1="${midX.toFixed(1)}" y1="${padT}" x2="${midX.toFixed(1)}" y2="${h - padB}" stroke="${vInk3}" stroke-width="1.2"/>`;
    shapList.forEach((s, i) => {
      const y = padT + i * rowH;
      const bw = (Math.abs(s.shap) / maxAbs) * halfW;
      const pos = s.shap >= 0;
      const col = pos ? vRed : vPri;
      const lblX = pos ? midX + bw + 6 : midX - bw - 6;
      body += `<g><title>${esc(s.feature)} ${s.smarts ? "(" + s.smarts + ")" : ""}</title>
        <text x="${padL - 8}" y="${y + 16}" text-anchor="end" font-size="11.2" font-family="monospace" font-weight="600" fill="${vInk}">${esc(s.feature)}</text>
        <rect x="${(pos ? midX : midX - bw).toFixed(1)}" y="${y + 5}" width="${Math.max(2, bw).toFixed(1)}" height="14" rx="3" fill="${col}" opacity="0.92"/>
        <text x="${lblX.toFixed(1)}" y="${y + 16}" text-anchor="${pos ? "start" : "end"}" font-size="10.8" font-family="monospace" font-weight="600" fill="${col}">${pos ? "+" : ""}${s.shap.toFixed(3)}</text></g>`;
    });
    body += `<text x="${padL + 6}" y="${h - 6}" font-size="10.2" font-weight="600" fill="${vPri}">${t("← 降低筛查边际", "← Lower PBT Margin")}</text>
             <text x="${padL + pw - 6}" y="${h - 6}" text-anchor="end" font-size="10.2" font-weight="600" fill="${vRed}">${t("提高筛查边际 →", "Higher PBT Margin →")}</text>`;
    return `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function buildRecommendation(prob, adStatus, flags, pred) {
    if (adStatus === "AD-out") {
      return t(
        "域外探索信号（Tier 3）：高分不代表可靠，需优先核查物质身份、同系物与实测 P/B/T 证据。",
        "Out-of-domain signal (Tier 3): high score does not imply reliability; prioritize identity, analogue, and measured P/B/T verification."
      );
    }
    if (prob >= 0.80 && !(flags && flags.length)) {
      return t(
        "高优审查工作层（Tier 1）：AD-in 且无警示标记，建议进入分端点 P/B/T 证据核查队列。",
        "Priority working tier (Tier 1): AD-in and flag-free; recommended for endpoint-specific P/B/T evidence verification."
      );
    }
    if (prob >= 0.80) {
      return t(
        "高分含可靠性标记（Tier 2）：保留优先审查，同时复核分支分歧、五种子波动与阈值距离。",
        "High-scoring with reliability flags (Tier 2): retain for review while checking branch disagreement, seed SD, and threshold distance."
      );
    }
    if (pred) {
      return t(
        "超过冻结分类阈值（0.581）：建议结合适用域、阈值距离 |p−0.581| 与相似开发记录联合判读。",
        "Above frozen classification threshold (0.581): interpret jointly with AD similarity, |p−0.581|, and nearest development records."
      );
    }
    return t(
      "较低关注信号（< 0.581）：不等于已证明 Non-PBT，仍建议结合用途与暴露语境留档。",
      "Lower-priority signal (< 0.581): does not prove Non-PBT status; retain alongside use and exposure context."
    );
  }

  function getLimitsHtml() {
    if (state.lang === "en") {
      return `<div style="display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px;font-size:12.4px;color:var(--ink-2);">
        <div class="eng-box"><strong>Frozen Read-Only Inference</strong><br/>5 seeds × 5 folds and saved meta-fusers run strictly read-only without retraining or threshold tuning.</div>
        <div class="eng-box"><strong>Threshold &amp; Error-Triage Axis</strong><br/>θ̄ = 0.581 is the classification cutoff; 0.80 is a review-tier cutoff only; |p−0.581| outperforms flag unions.</div>
        <div class="eng-box"><strong>Ring-F Coverage Blind Spot</strong><br/>Global AD ≥ 0.30 can mask one-sided reference gaps for Ring-F chemotypes; inspect dual-class neighbors.</div>
        <div class="eng-box"><strong>Scientific Scope</strong><br/>Designed for research screening triage and endpoint evidence organization, not regulatory PBT designation.</div>
      </div>`;
    }
    return `<div style="display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px;font-size:12.4px;color:var(--ink-2);">
      <div class="eng-box"><strong>冻结只读推理</strong><br/>5 种子 × 5 折模型与保存融合器只读运行，不重训、不改阈值。</div>
      <div class="eng-box"><strong>阈值与强检错轴</strong><br/>θ̄ = 0.581 为分类线；0.80 仅为人工审查截断；|p−0.581| 检错率优于警示并集。</div>
      <div class="eng-box"><strong>环氟覆域盲区</strong><br/>通用 AD≥0.30 可能掩盖特定化学型单边参考缺口，环氟物需核查双类邻居。</div>
      <div class="eng-box"><strong>科学使用定位</strong><br/>仅用于研究筛查排序与分端点证据核查组织，不构成监管 PBT 认定。</div>
    </div>`;
  }

  // ==================== TAB 1: WORKBENCH ENGINE ====================
  const PRESETS = [
    { key: "s69", zh: "S127-69 环氟液晶", en: "S127-69 Ring-F", q: s127ById.get(69).smi },
    { key: "fig6a", zh: "PFAS 真阳性 (SHAP)", en: "PFAS TP", q: DATA.medoid_cases[0].smiles },
    { key: "echa", zh: "ECHA 监管阴性", en: "ECHA Not-PBT", q: DATA.echa_case.smiles },
    { key: "fig6b", zh: "多环麝香 假阳性", en: "Musk FP", q: DATA.medoid_cases[1].smiles },
    { key: "fig6c", zh: "过氧化物 假阴性", en: "Peroxide FN", q: DATA.medoid_cases[2].smiles },
    { key: "cco", zh: "乙醇 CCO", en: "Ethanol CCO", q: "CCO" },
  ];

  function renderPresets(activeKey = "") {
    state.activePresetKey = activeKey;
    $("#presetChips").innerHTML = PRESETS.map((p) => `<button type="button" class="chip ${activeKey === p.key ? "active" : ""}" data-preset="${p.key}">${esc(state.lang === "zh" ? p.zh : p.en)}</button>`).join("");
    $$("#presetChips .chip").forEach((btn) => btn.addEventListener("click", () => {
      const p = PRESETS.find((x) => x.key === btn.dataset.preset);
      if (!p) return;
      $("#smilesInput").value = p.q;
      renderPresets(p.key);
      runSingleQuery(p.q, p.key);
    }));
  }

  function setSingleNotice(msg, type = "info") {
    const el = $("#singleNotice");
    if (!msg) { el.classList.add("hidden"); return; }
    el.textContent = msg;
    el.className = `notice-box ${type}`;
  }

  function destroyActive3D() {
    if (state.active3DViewer) {
      state.active3DViewer.destroy();
      state.active3DViewer = null;
    }
  }

  function computeFallbackAtomShap(smiles, shapList) {
    if (!HAS_BROWSER_ENGINE || !smiles) return null;
    try {
      let sList = shapList;
      if (!sList || !sList.length) {
        sList = window.PBTBrowserEngine.predictOffline(smiles, window.PBT_BROWSER_GBDT).top_shap;
      }
      return window.PBTBrowserEngine.estimateAtomShap(smiles, sList);
    } catch (_) {
      return null;
    }
  }

  async function mountStudioViewport(smiles, fallback2DSvg, atomShap = null) {
    destroyActive3D();
    const canvas = $("#studio3DCanvas");
    const full2D = $("#studio2DFull");
    const inset2D = $("#studio2DInset");
    const methodBadge = $("#conformerMethodBadge");
    if (!canvas) return;

    const insetLbl = t("2D 切换", "2D View");
    let svg2d = fallback2DSvg;
    if (!svg2d && HAS_BROWSER_ENGINE) {
      try { svg2d = window.PBTBrowserEngine.renderSmiles2DSvg(window.PBTBrowserEngine.parseSmilesSingle(smiles)); } catch (_) {}
    }
    if (full2D && svg2d) full2D.innerHTML = svg2d;
    if (inset2D && svg2d) inset2D.innerHTML = `${svg2d}<span class="mol-inset-tag">${insetLbl}</span>`;

    // Fetch live RDKit CoordGen SVG if server connected and fallback wasn't already RDKit SVG
    if (state.rdkitAvailable && (!fallback2DSvg || !fallback2DSvg.includes("RDKit"))) {
      fetch(apiUrl(`/api/svg?smiles=${encodeURIComponent(smiles)}`))
        .then((r) => (r.ok ? r.text() : null))
        .then((svg) => {
          if (svg && state.currentSmiles === smiles) {
            if (full2D) full2D.innerHTML = svg;
            if (inset2D) inset2D.innerHTML = `${svg}<span class="mol-inset-tag">${t("2D 切换", "2D View")}</span>`;
          }
        }).catch(() => {});
    }

    // Load 3D Conformer: prefer RDKit ETKDGv3+MMFF94 via /api/conformer3d, fallback to pure-JS 3D!
    let conf = null;
    if (state.rdkitAvailable) {
      try {
        const resp = await fetch(apiUrl(`/api/conformer3d?smiles=${encodeURIComponent(smiles)}`));
        if (resp.ok) {
          const j = await resp.json();
          if (j.ok && j.conformer) {
            conf = j.conformer;
            if (atomShap && conf.atoms) {
              conf.atoms.forEach((a, i) => { if (i < atomShap.length) a.shap = atomShap[i]; });
            }
          }
        }
      } catch (_) {}
    }
    if (!conf && HAS_MOL3D) {
      try { conf = window.PBTMol3D.generateOffline3D(smiles, atomShap); } catch (_) {}
    }
    if (conf && HAS_MOL3D && $("#studio3DCanvas") && state.currentSmiles === smiles) {
      if (methodBadge) methodBadge.textContent = `${conf.method} · ${conf.n_heavy} ${t("重原子", "heavy atoms")}`;
      state.active3DViewer = window.PBTMol3D.mountViewer($("#studio3DCanvas"), conf, {
        autoSpin: true, showLabels: true, showShapHalo: true, lang: state.lang,
      });
    }
  }

  function renderUnifiedWorkbench(vm, preserveUi = false) {
    state.currentSmiles = vm.smiles;
    state.currentSvg2d = vm.svg2d || null;
    const resolvedAtomShap = (vm.atomShap && vm.atomShap.length) ? vm.atomShap : computeFallbackAtomShap(vm.smiles, vm.shapList);
    state.currentAtomShap = resolvedAtomShap;

    const isPos = vm.prob >= 0.581;
    const tdist = Math.abs(vm.prob - 0.581);

    let desc = vm.descriptors;
    if (!desc && HAS_BROWSER_ENGINE) {
      try { desc = window.PBTBrowserEngine.extractFeatures(vm.smiles).descriptors; } catch (_) { desc = {}; }
    }

    const rf = vm.ringF || { is_ring_f: false };
    const ringfPill = rf.is_ring_f
      ? `<span class="metric-pill ${rf.both03 ? "teal" : "amber"}">${t("Ring-F 覆域", "Ring-F Cov")}: +${rf.p03}/−${rf.g03} ${rf.both03 ? "✓" : t("(缺口)", "(Gap)")}</span>`
      : `<span class="metric-pill primary">${t("非环氟化学型", "Non-Ring-F")}</span>`;

    const descKeys = ["MolWt", "LogP", "TPSA", "NumHalogens", "NumHAcceptors", "NumHDonors", "HeavyAtomCount", "NumAromaticRings", "NumRotatableBonds", "BertzCT", "PctCarbon"];

    const availPanes = [];
    if (vm.shapList) availPanes.push("shap");
    if (vm.branchItems) availPanes.push("branch");
    availPanes.push("props");
    if (vm.neighborsHtml) availPanes.push("sim");
    if (vm.evidenceHtml) availPanes.push("ev");
    availPanes.push("limits");

    const activePane = (preserveUi && availPanes.includes(state.currentDetailPane)) ? state.currentDetailPane : availPanes[0];
    state.currentDetailPane = activePane;
    const activeVMode = preserveUi ? state.currentViewportMode : "3d";
    state.currentViewportMode = activeVMode;

    const root = $("#singleResultRoot");
    root.innerHTML = `
      <div class="bento-workbench">
        <div class="studio-card mol-stage-card">
          <div class="mol-stage-top">
            <div>
              <strong style="font-size:14.5px;">${esc(vm.title)}</strong>
              <span class="muted-text mono-sm" style="margin-left:8px;">${esc(vm.formula || "")}</span>
            </div>
            <div class="segmented" id="viewportModeToggle">
              <button class="seg-btn ${activeVMode === "2d" ? "active" : ""}" data-vmode="2d" type="button">${t("2D 结构", "2D View")}</button>
              <button class="seg-btn ${activeVMode === "3d" ? "active" : ""}" data-vmode="3d" type="button">${t("3D 构象", "3D View")}</button>
            </div>
          </div>

          <div class="mol-viewport-frame">
            <canvas id="studio3DCanvas" class="mol-3d-canvas ${activeVMode === "2d" ? "hidden" : ""}"></canvas>
            <div id="studio2DFull" class="mol-2d-full ${activeVMode === "3d" ? "hidden" : ""}"></div>
            <div id="studio2DInset" class="mol-inset-2d ${activeVMode === "2d" ? "hidden" : ""}" title="${t("点击切换 2D 大图", "Switch to 2D View")}"></div>
            <div class="mol-3d-controls ${activeVMode === "2d" ? "hidden" : ""}" id="v3dControls">
              <button class="v3d-btn active" id="v3dSpinBtn" type="button">${t("旋转", "Spin")}</button>
              <button class="v3d-btn active" id="v3dLabelBtn" type="button">${t("原子", "Labels")}</button>
              <button class="v3d-btn active" id="v3dShapBtn" type="button">${t("SHAP热区", "SHAP Heat")}</button>
              <button class="v3d-btn" id="v3dResetBtn" type="button">${t("重置", "Reset")}</button>
            </div>
          </div>

          <div class="mol-meta-footer">
            <div class="smiles-copy-bar">
              <span class="smiles-code-inline" title="${esc(vm.smiles)}">${esc(vm.smiles)}</span>
              <button class="copy-mini" id="copyMainSmiBtn" type="button">${t("复制", "Copy")}</button>
            </div>
            <span class="badge badge-slate" id="conformerMethodBadge">${t("3D 构象加载中…", "Loading 3D conformer…")}</span>
          </div>
        </div>

        <div class="bento-right-stack">
          <div class="studio-card">
            <div class="verdict-row">
              <h2 class="verdict-h2 ${isPos ? "verdict-pos" : "verdict-neg"}">${isPos ? t("PBT 筛查阳性（≥ 0.581）", "PBT Positive (≥ 0.581)") : t("PBT 筛查阴性（< 0.581）", "PBT Negative (< 0.581)")}</h2>
              <span class="badge ${vm.badgeCls || "badge-teal"}">${esc(vm.engineLabel)}</span>
            </div>

            <div class="gauge-radar-grid">
              <div class="gauge-box">${renderArcGaugeSvg(vm.prob)}</div>
              <div class="radar-box">${renderRadarSvg(desc, vm.adSim)}</div>
            </div>

            <div class="pill-metrics-row">
              <span class="metric-pill ${vm.adStatus === "AD-in" ? "teal" : "crimson"}">${esc(vm.adStatus)} · Sim ${fmt(vm.adSim, 3)}</span>
              ${ringfPill}
              <span class="metric-pill primary">Tier ${vm.tier} · |p−0.581| = ${fmt(tdist, 3)}</span>
            </div>
            <div class="rec-strip">${esc(vm.recommendation)}</div>
            ${vm.upgradeHint ? `<p class="muted-text" style="font-size:11.8px;margin-top:8px;">${esc(vm.upgradeHint)}</p>` : ""}
          </div>

          <div class="studio-card">
            <div class="detail-tabs">
              ${vm.shapList ? `<button class="detail-tab ${activePane === "shap" ? "active" : ""}" data-pane="shap" type="button">${t("局部归因 (SHAP)", "Local SHAP")}</button>` : ""}
              ${vm.branchItems ? `<button class="detail-tab ${activePane === "branch" ? "active" : ""}" data-pane="branch" type="button">${t("三分支共识", "3-Branch Consensus")}</button>` : ""}
              <button class="detail-tab ${activePane === "props" ? "active" : ""}" data-pane="props" type="button">${t("理化描述符", "Descriptors")}</button>
              ${vm.neighborsHtml ? `<button class="detail-tab ${activePane === "sim" ? "active" : ""}" data-pane="sim" type="button">${t("开发集最近邻", "Dev Neighbors")}</button>` : ""}
              ${vm.evidenceHtml ? `<button class="detail-tab ${activePane === "ev" ? "active" : ""}" data-pane="ev" type="button">${t("P / B / T 证据", "P / B / T Evidence")}</button>` : ""}
              <button class="detail-tab ${activePane === "limits" ? "active" : ""}" data-pane="limits" type="button">${t("方法边界", "Boundaries")}</button>
            </div>

            ${vm.shapList ? `<div class="detail-pane ${activePane === "shap" ? "active" : ""}" data-pane="shap"><div class="chart-box">${renderShapSvg(vm.shapList)}</div>${vm.fgText ? `<p class="muted-text" style="margin-top:6px;font-size:12px;"><strong>${t("结构官能团：", "Functional Groups: ")}</strong>${esc(vm.fgText)}</p>` : ""}</div>` : ""}
            ${vm.branchItems ? `<div class="detail-pane ${activePane === "branch" ? "active" : ""}" data-pane="branch"><div class="chart-box">${renderBranchBarSvg(vm.branchItems)}</div></div>` : ""}
            <div class="detail-pane ${activePane === "props" ? "active" : ""}" data-pane="props">
              <div class="table-wrap"><table class="data-table"><thead><tr><th>${t("分子描述符", "Descriptor")}</th><th>${t("数值", "Value")}</th><th>${t("分子描述符", "Descriptor")}</th><th>${t("数值", "Value")}</th></tr></thead><tbody>
                ${Array.from({ length: Math.ceil(descKeys.length / 2) }, (_, idx) => {
                  const k1 = descKeys[idx * 2], k2 = descKeys[idx * 2 + 1];
                  return `<tr><td><code>${k1}</code></td><td class="mono-sm">${fmt(desc[k1], 3)}</td><td>${k2 ? `<code>${k2}</code>` : ""}</td><td class="mono-sm">${k2 ? fmt(desc[k2], 3) : ""}</td></tr>`;
                }).join("")}
              </tbody></table></div>
            </div>
            ${vm.neighborsHtml ? `<div class="detail-pane ${activePane === "sim" ? "active" : ""}" data-pane="sim">${vm.neighborsHtml}</div>` : ""}
            ${vm.evidenceHtml ? `<div class="detail-pane ${activePane === "ev" ? "active" : ""}" data-pane="ev">${vm.evidenceHtml}</div>` : ""}
            <div class="detail-pane ${activePane === "limits" ? "active" : ""}" data-pane="limits">${getLimitsHtml()}</div>
          </div>
        </div>
      </div>`;

    const setViewportMode = (mode) => {
      state.currentViewportMode = mode;
      $$("#viewportModeToggle .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.vmode === mode));
      const is3d = mode === "3d";
      $("#studio3DCanvas").classList.toggle("hidden", !is3d);
      $("#studio2DInset").classList.toggle("hidden", !is3d);
      $("#v3dControls").classList.toggle("hidden", !is3d);
      $("#studio2DFull").classList.toggle("hidden", is3d);
    };
    $$("#viewportModeToggle .seg-btn").forEach((b) => b.addEventListener("click", () => setViewportMode(b.dataset.vmode)));
    $("#studio2DInset").addEventListener("click", () => setViewportMode("2d"));

    $("#v3dSpinBtn").addEventListener("click", (e) => { if (state.active3DViewer) e.currentTarget.classList.toggle("active", state.active3DViewer.toggleSpin()); });
    $("#v3dLabelBtn").addEventListener("click", (e) => { if (state.active3DViewer) e.currentTarget.classList.toggle("active", state.active3DViewer.toggleLabels()); });
    $("#v3dShapBtn").addEventListener("click", (e) => { if (state.active3DViewer) e.currentTarget.classList.toggle("active", state.active3DViewer.toggleShap()); });
    $("#v3dResetBtn").addEventListener("click", () => { if (state.active3DViewer) state.active3DViewer.reset(); });

    $("#copyMainSmiBtn").addEventListener("click", (e) => {
      navigator.clipboard?.writeText(vm.smiles).catch(() => {});
      e.currentTarget.textContent = t("已复制", "Copied");
      setTimeout(() => { e.currentTarget.textContent = t("复制", "Copy"); }, 1200);
    });

    const dTabs = $$("#singleResultRoot .detail-tab");
    const dPanes = $$("#singleResultRoot .detail-pane");
    dTabs.forEach((tb) => tb.addEventListener("click", () => {
      state.currentDetailPane = tb.dataset.pane;
      dTabs.forEach((x) => x.classList.toggle("active", x === tb));
      dPanes.forEach((p) => p.classList.toggle("active", p.dataset.pane === tb.dataset.pane));
    }));

    mountStudioViewport(vm.smiles, vm.svg2d, resolvedAtomShap);
  }

  function showLiveResult(res, preserveUi = false) {
    state.lastViewCtx = { kind: "live", payload: res };
    renderUnifiedWorkbench({
      title: `${t("实时分子筛查", "Live Screening")} · ${res.formula}`,
      formula: res.formula,
      smiles: res.canonical_smiles,
      prob: res.probability,
      adSim: res.ad_similarity,
      adStatus: res.ad_status,
      tier: res.review_tier,
      ringF: res.ring_f,
      engineLabel: t("实时 5×5 冻结深度集成", "Live 5×5 Frozen Ensemble"),
      badgeCls: "badge-green",
      recommendation: buildRecommendation(res.probability, res.ad_status, res.flags, res.prediction),
      descriptors: res.descriptors,
      shapList: res.top_shap,
      atomShap: res.atom_shap,
      fgText: formatFgList(res.functional_groups),
      svg2d: res.svg,
      branchItems: [
        { label: t("CatBoost (177维)", "CatBoost (177-dim)"), v: res.branch_probabilities["CatBoost"] },
        { label: t("D-MPNN (有向图)", "D-MPNN (Graph)"), v: res.branch_probabilities["D-MPNN"] },
        { label: "SMILES Transformer", v: res.branch_probabilities["SMILES Transformer"] },
        { label: "CatBoost calibrated", v: res.fusion_probabilities["CatBoost calibrated"], fusion: true },
        { label: "Global Stacking", v: res.fusion_probabilities["Global Stacking"], fusion: true },
        { label: t("Anchored Gate (主输出)", "Anchored Gate (Primary)"), v: res.fusion_probabilities["Anchored Gate"], accent: true },
      ],
      neighborsHtml: `<div class="table-wrap"><table class="data-table"><thead><tr><th>${t("开发集 Index", "Dev Index")}</th><th>Tanimoto</th><th>${t("标签", "Label")}</th><th>${t("证据层", "Tier")}</th><th>SMILES</th></tr></thead><tbody>
        ${res.similar_compounds.map((c) => `<tr><td class="nowrap"><code>${c.index}</code></td><td class="nowrap"><strong>${fmt(c.similarity, 3)}</strong></td><td class="nowrap"><span class="badge ${c.label === 1 ? "badge-red" : "badge-green"}">${c.label}</span></td><td class="nowrap"><code>${esc(c.tier)}</code></td><td><code style="font-size:11px;word-break:break-all">${esc(c.smiles)}</code></td></tr>`).join("")}
      </tbody></table></div>`,
    }, preserveUi);
  }

  function showBrowserOfflineResult(res, preserveUi = false) {
    state.lastViewCtx = { kind: "offline", payload: res };
    const m = res.model_metrics || {};
    renderUnifiedWorkbench({
      title: `${t("实时分子筛查", "Live Screening")} · ${res.formula}`,
      formula: res.formula,
      smiles: res.canonical_smiles,
      prob: res.probability,
      adSim: res.ad_similarity,
      adStatus: res.ad_status,
      tier: res.review_tier,
      ringF: res.ring_f,
      engineLabel: `${t("浏览器内置 GBDT", "Browser GBDT")} · AUROC ${m.test_auroc ? Number(m.test_auroc).toFixed(3) : "0.976"}`,
      badgeCls: "badge-teal",
      recommendation: buildRecommendation(res.probability, res.ad_status, res.flags, res.prediction),
      upgradeHint: t(
        "当前运行纯浏览器离线 GBDT 模型（零 Python 依赖）；运行本地「启动PBT演示网页.command」可自动切换为完整 5×5 深度融合 + RDKit 3D + 25 模型原生 SHAP。",
        "Running zero-dependency in-browser GBDT; start the local server to auto-upgrade to the full 5×5 ensemble, RDKit 3D, and 25-model native SHAP."
      ),
      descriptors: res.descriptors,
      shapList: res.top_shap,
      atomShap: res.atom_shap,
      fgText: formatFgList(res.functional_groups),
      svg2d: res.svg,
      neighborsHtml: `<div class="table-wrap"><table class="data-table"><thead><tr><th>${t("开发集 Index", "Dev Index")}</th><th>${t("128位指纹 Tanimoto", "128-bit Tanimoto")}</th><th>${t("标签", "Label")}</th><th>${t("参考类别", "Reference")}</th></tr></thead><tbody>
        ${res.similar_compounds.map((c) => `<tr><td class="nowrap"><code>${c.index}</code></td><td class="nowrap"><strong>${fmt(c.similarity, 3)}</strong></td><td class="nowrap"><span class="badge ${c.label === 1 ? "badge-red" : "badge-green"}">${c.label}</span></td><td class="nowrap"><code>${esc(c.tier)}</code></td></tr>`).join("")}
      </tbody></table></div>`,
    }, preserveUi);
  }

  function showS127Result(r, preserveUi = false) {
    state.lastViewCtx = { kind: "s127", payload: r };
    const curated = curatedById.get(r.id);
    const isPos = r.gate >= 0.581;
    let shapList = null, atomShap = null;
    if (HAS_BROWSER_ENGINE) {
      try {
        const off = window.PBTBrowserEngine.predictOffline(r.smi, window.PBT_BROWSER_GBDT);
        shapList = off.top_shap.slice(0, 8);
        atomShap = off.atom_shap;
      } catch (_) {}
    }
    renderUnifiedWorkbench({
      title: `S127-${r.id} ${r.abbr ? "· " + r.abbr : ""}`,
      formula: r.formula || "",
      smiles: r.smi,
      prob: r.gate,
      adSim: r.sim,
      adStatus: r.ad,
      tier: r.tier,
      ringF: r.rf && r.rf_cov ? { is_ring_f: true, p03: r.rf_cov.p03, g03: r.rf_cov.g03, both03: r.rf_cov.both03, p05: r.rf_cov.p05, g05: r.rf_cov.g05 } : { is_ring_f: false },
      engineLabel: t("S127 v5 冻结预测", "S127 v5 Frozen Forecast"),
      badgeCls: "badge-teal",
      recommendation: buildRecommendation(r.gate, r.ad, r.flags, isPos ? 1 : 0),
      shapList,
      atomShap,
      branchItems: [
        { label: t("CatBoost (177维)", "CatBoost (177-dim)"), v: r.cb },
        { label: t("D-MPNN (有向图)", "D-MPNN (Graph)"), v: r.dmpnn },
        { label: "SMILES Transformer", v: r.trans },
        { label: "CatBoost calibrated", v: r.cb_cal, fusion: true },
        { label: "Global Stacking", v: r.stack, fusion: true },
        { label: t("Anchored Gate (主输出)", "Anchored Gate (Primary)"), v: r.gate, accent: true },
      ],
      neighborsHtml: `<table class="data-table"><tbody>
        <tr><th>${t("最近开发集记录", "Nearest Dev Record")}</th><td><code>Index ${esc(r.nn_idx)}</code> · ${t("标签", "Label")} <span class="badge ${r.nn_lbl === 1 ? "badge-red" : "badge-green"}">${r.nn_lbl === 1 ? t("阳性 (1)", "Positive (1)") : t("阴性 (0)", "Negative (0)")}</span> · Tanimoto <strong>${fmt(r.sim, 4)}</strong></td></tr>
        <tr><th>${t("最近邻 SMILES", "Nearest SMILES")}</th><td><code style="word-break:break-all">${esc(r.nn_smi)}</code></td></tr>
        <tr><th>${t("Murcko 骨架", "Murcko Scaffold")}</th><td><code>${esc(r.scaf || t("无环结构", "Acyclic"))}</code> (${esc(friendlyScaffold(r.scaf))})</td></tr>
        <tr><th>${t("CAS / 名称", "CAS / Name")}</th><td><code>${esc(r.cas || "—")}</code> · ${esc(r.name || "")}</td></tr>
      </tbody></table>`,
      evidenceHtml: curated ? `<table class="data-table"><tbody>
        <tr><th>${t("证据分类", "Category")}</th><td><span class="badge badge-slate">${esc(curated.cat)}</span> · ${esc(curated.role)}</td></tr>
        <tr><th>P / B / T</th><td><strong>P:</strong> ${esc(curated.p_ev)}<br/><strong>B:</strong> ${esc(curated.b_ev)}<br/><strong>T:</strong> ${esc(curated.t_ev)}</td></tr>
        <tr><th>${t("环境与监管", "Context")}</th><td>${esc(curated.env_ctx)} / ${esc(curated.reg_ctx)}</td></tr>
        <tr><th>${t("审计结论", "Conclusion")}</th><td><strong>${esc(curated.interp)}</strong></td></tr>
      </tbody></table>` : null,
    }, preserveUi);
  }

  function showMedoidResult(med, preserveUi = false) {
    state.lastViewCtx = { kind: "medoid", payload: med };
    renderUnifiedWorkbench({
      title: state.lang === "zh" ? med.title_zh : med.title_en,
      formula: `Figure 6 Panel ${med.panel}`,
      smiles: med.smiles,
      prob: med.gate_prob,
      adSim: 0.72,
      adStatus: "AD-in",
      tier: med.gate_prob >= 0.80 ? 1 : 4,
      ringF: { is_ring_f: false },
      engineLabel: `${med.tier} · ${t("25 模型原生 SHAP", "25-Model Native SHAP")}`,
      badgeCls: med.label === 1 ? "badge-red" : "badge-green",
      recommendation: state.lang === "zh" ? med.note_zh : med.note_en,
      shapList: med.top_shap,
      atomShap: computeFallbackAtomShap(med.smiles, med.top_shap),
      svg2d: med.svg,
    }, preserveUi);
  }

  function showEchaResult(ec, preserveUi = false) {
    state.lastViewCtx = { kind: "echa", payload: ec };
    let shapList = null, atomShap = null;
    if (HAS_BROWSER_ENGINE) {
      try {
        const off = window.PBTBrowserEngine.predictOffline(ec.smiles, window.PBT_BROWSER_GBDT);
        shapList = off.top_shap.slice(0, 8);
        atomShap = off.atom_shap;
      } catch (_) {}
    }
    renderUnifiedWorkbench({
      title: t(`ECHA 冻结后独立监管核查 (${ec.cas})`, `ECHA Post-Freeze Regulatory Check (${ec.cas})`),
      formula: ec.formula,
      smiles: ec.smiles,
      prob: ec.gate_prob,
      adSim: ec.ad_sim,
      adStatus: ec.ad_status,
      tier: 4,
      ringF: { is_ring_f: false },
      engineLabel: t("与 ECHA 官方 Not-PBT 结论一致", "Matches ECHA Not-PBT Determination"),
      badgeCls: "badge-green",
      recommendation: state.lang === "zh" ? ec.conclusion_zh : ec.conclusion_en,
      shapList,
      atomShap,
    }, preserveUi);
  }

  async function runSingleQuery(rawInput, presetHint = "") {
    const q = (rawInput || "").trim();
    if (!q) { setSingleNotice(t("请先输入 SMILES、CAS 或 S127 编号。", "Please enter a SMILES, CAS, or S127 ID."), "error"); return; }
    setSingleNotice("");

    const isDirectId = /^s127-\d+$/i.test(q) || /^\d{4,7}-\d{2}-\d$/.test(q);
    if (state.liveAvailable && !isDirectId && !presetHint.startsWith("fig6")) {
      await runLiveSingle(q);
      return;
    }

    const med = DATA.medoid_cases.find((c) => c.smiles === q || (presetHint && `fig6${c.panel.toLowerCase()}` === presetHint));
    if (med) { showMedoidResult(med); return; }
    if (q.toLowerCase() === DATA.echa_case.cas.toLowerCase() || q === DATA.echa_case.smiles || presetHint === "echa") {
      showEchaResult(DATA.echa_case); return;
    }
    const s127Hit = s127ByKey.get(q) || s127ByKey.get(q.toLowerCase()) || s127ByKey.get(q.replace(/^0+/, "").toLowerCase());
    if (s127Hit) { showS127Result(s127Hit); return; }

    if (state.liveAvailable) {
      await runLiveSingle(q);
      return;
    }
    if (HAS_BROWSER_ENGINE) {
      try {
        showBrowserOfflineResult(window.PBTBrowserEngine.predictOffline(q, window.PBT_BROWSER_GBDT));
      } catch (err) {
        setSingleNotice(t(`SMILES 解析失败：${err.message}。请输入合法有机分子 SMILES（如 CCO、c1ccccc1）。`, `Invalid SMILES: ${err.message}. Enter a valid organic SMILES (e.g., CCO, c1ccccc1).`), "error");
      }
    }
  }

  async function runLiveSingle(smiles) {
    setSingleNotice(
      state.liveLoaded
        ? t("正在执行 5×5 冻结深度集成推理…", "Running 5×5 frozen multimodal inference…")
        : t("正在加载 5×5 冻结模型（首次约 10 秒，后续 <0.5 秒）…", "Loading 5×5 frozen ensemble (~10s first run, <0.5s after)…"),
      "info"
    );
    try {
      const resp = await fetch(apiUrl("/api/predict"), {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ smiles }),
      });
      const j = await resp.json();
      if (!resp.ok || !j.ok) { setSingleNotice(j.error || t("推理失败", "Inference failed"), "error"); return; }
      state.liveLoaded = true;
      updateStatusBadge();
      setSingleNotice("");
      showLiveResult(j.result);
    } catch (err) {
      if (HAS_BROWSER_ENGINE) {
        try {
          setSingleNotice(t("本地 5×5 服务未响应，已自动无缝切换至浏览器内置 GBDT 推理。", "Local 5×5 backend unavailable; switched seamlessly to in-browser GBDT."), "warn");
          showBrowserOfflineResult(window.PBTBrowserEngine.predictOffline(smiles, window.PBT_BROWSER_GBDT));
          return;
        } catch (_) {}
      }
      setSingleNotice(t(`推理请求失败：${err.message}`, `Request failed: ${err.message}`), "error");
    }
  }

  // ==================== TAB 2: GNPS2 5-STAGE BATCH PIPELINE ====================
  function setBatchNotice(msg, type = "info") {
    const el = $("#batchNotice");
    if (!msg) { el.classList.add("hidden"); return; }
    el.textContent = msg;
    el.className = `notice-box ${type}`;
  }

  function updateStepper(activeStage, doneUpTo, pctVal, statusText) {
    $$("#pipelineStepper .step-node").forEach((n) => {
      const s = Number(n.dataset.step);
      n.classList.toggle("done", s <= doneUpTo);
      n.classList.toggle("active", s === activeStage && s > doneUpTo);
    });
    $$("#pipelineStepper .step-line").forEach((ln, idx) => {
      ln.classList.toggle("done", idx + 1 <= doneUpTo);
    });
    $("#batchProgressBar").style.width = `${Math.max(0, Math.min(100, pctVal))}%`;
    if (statusText) $("#batchProgressText").textContent = statusText;
  }

  function arrayBufferToBase64(buf) {
    const bytes = new Uint8Array(buf);
    let bin = "";
    for (let i = 0; i < bytes.length; i += 0x8000) bin += String.fromCharCode.apply(null, bytes.subarray(i, i + 0x8000));
    return btoa(bin);
  }

  async function inflateRawBytes(u8) {
    if (typeof DecompressionStream === "undefined") throw new Error(t("浏览器不支持原生 deflate，请另存为 .csv。", "Browser lacks native deflate; please save as .csv."));
    const ds = new DecompressionStream("deflate-raw");
    const w = ds.writable.getWriter(); w.write(u8); w.close();
    const chunks = [], r = ds.readable.getReader();
    while (true) { const { value, done } = await r.read(); if (done) break; chunks.push(value); }
    const out = new Uint8Array(chunks.reduce((s, c) => s + c.length, 0));
    let off = 0; chunks.forEach((c) => { out.set(c, off); off += c.length; });
    return out;
  }

  async function parseXlsxClient(arrayBuf) {
    const bytes = new Uint8Array(arrayBuf), view = new DataView(arrayBuf);
    let eocd = -1;
    for (let i = bytes.length - 22; i >= Math.max(0, bytes.length - 65557); i--) {
      if (view.getUint32(i, true) === 0x06054b50) { eocd = i; break; }
    }
    if (eocd < 0) throw new Error(t("无效的 .xlsx 文件。", "Invalid .xlsx file."));
    const cdCount = view.getUint16(eocd + 10, true);
    let cdOff = view.getUint32(eocd + 16, true);
    const dec = new TextDecoder("utf-8"), entries = new Map();
    for (let k = 0; k < cdCount; k++) {
      if (view.getUint32(cdOff, true) !== 0x02014b50) break;
      const method = view.getUint16(cdOff + 10, true), compSize = view.getUint32(cdOff + 20, true);
      const nLen = view.getUint16(cdOff + 28, true), eLen = view.getUint16(cdOff + 30, true), cLen = view.getUint16(cdOff + 32, true);
      const locOff = view.getUint32(cdOff + 42, true);
      const name = dec.decode(bytes.subarray(cdOff + 46, cdOff + 46 + nLen));
      cdOff += 46 + nLen + eLen + cLen;
      if (name === "xl/sharedStrings.xml" || name === "xl/worksheets/sheet1.xml") {
        const lN = view.getUint16(locOff + 26, true), lE = view.getUint16(locOff + 28, true);
        const slice = bytes.subarray(locOff + 30 + lN + lE, locOff + 30 + lN + lE + compSize);
        const plain = method === 0 ? slice : (method === 8 ? await inflateRawBytes(slice) : null);
        if (plain) entries.set(name, dec.decode(plain));
      }
    }
    const shXml = entries.get("xl/worksheets/sheet1.xml");
    if (!shXml) throw new Error(t("未找到工作表 sheet1。", "Worksheet sheet1 not found."));
    const parser = new DOMParser(), shared = [];
    if (entries.has("xl/sharedStrings.xml")) {
      const ss = parser.parseFromString(entries.get("xl/sharedStrings.xml"), "application/xml");
      Array.from(ss.getElementsByTagName("si")).forEach((si) => shared.push(Array.from(si.getElementsByTagName("t")).map((x) => x.textContent || "").join("")));
    }
    const sh = parser.parseFromString(shXml, "application/xml"), grid = [];
    const colIdx = (ref) => { let idx = 0; for (const ch of (/^([A-Z]+)/i.exec(ref || "")?.[1] || "A").toUpperCase()) idx = idx * 26 + (ch.charCodeAt(0) - 64); return idx - 1; };
    Array.from(sh.getElementsByTagName("row")).forEach((rowEl) => {
      const arr = [];
      Array.from(rowEl.getElementsByTagName("c")).forEach((cEl) => {
        const ci = colIdx(cEl.getAttribute("r")), cType = cEl.getAttribute("t");
        let val = "";
        if (cType === "s") { const v = cEl.getElementsByTagName("v")[0]; val = v ? (shared[parseInt(v.textContent, 10)] ?? "") : ""; }
        else if (cType === "inlineStr") val = Array.from(cEl.getElementsByTagName("t")).map((x) => x.textContent || "").join("");
        else { const v = cEl.getElementsByTagName("v")[0]; val = v ? (v.textContent || "") : ""; }
        arr[ci] = String(val).trim();
      });
      if (arr.some(Boolean)) grid.push(arr);
    });
    if (grid.length < 2) throw new Error(t("工作表为空。", "Worksheet is empty."));
    const headers = grid[0].map((h, i) => (h || `Col_${i + 1}`).trim());
    const smiIdx = headers.findIndex((h) => ["smiles", "canonical_smiles"].includes(h.toLowerCase()));
    if (smiIdx === -1) throw new Error(t("未找到 SMILES 列。", "SMILES column not found."));
    const idIdx = headers.findIndex((h) => ["id", "norman_list_id", "cas", "name", "编号"].includes(h.toLowerCase()));
    const preview = [], records = [];
    for (let i = 1; i < grid.length; i++) {
      if (records.length >= 200) throw new Error(t("每批最多 200 条记录。", "Maximum 200 rows per batch."));
      const cols = grid[i], obj = {}; headers.forEach((h, j) => { obj[h] = cols[j] ?? ""; });
      if (preview.length < 8) preview.push(obj);
      records.push({ row: i, id: idIdx !== -1 && cols[idIdx] ? cols[idIdx] : `Row_${i}`, smiles: (cols[smiIdx] || "").trim() });
    }
    return { headers, smiles_col: headers[smiIdx], count: records.length, preview, records };
  }

  function parseCsvClient(text) {
    const lines = text.split(/\r?\n/).map((l) => l.trim()).filter(Boolean);
    if (lines.length < 2) throw new Error(t("CSV 文件为空。", "CSV file is empty."));
    const headers = lines[0].split(",").map((h) => h.trim().replace(/^"|"$/g, ""));
    const smiIdx = headers.findIndex((h) => ["smiles", "canonical_smiles"].includes(h.toLowerCase()));
    if (smiIdx === -1) throw new Error(t("未找到 SMILES 列。", "SMILES column not found."));
    const idIdx = headers.findIndex((h) => ["id", "norman_list_id", "cas", "name", "编号"].includes(h.toLowerCase()));
    const preview = [], records = [];
    for (let i = 1; i < lines.length; i++) {
      if (records.length >= 200) throw new Error(t("每批最多 200 条记录。", "Maximum 200 rows per batch."));
      const cols = lines[i].split(",").map((c) => c.trim().replace(/^"|"$/g, ""));
      if (!cols.some(Boolean)) continue;
      const obj = {}; headers.forEach((h, j) => { obj[h] = cols[j] ?? ""; });
      if (preview.length < 8) preview.push(obj);
      records.push({ row: i, id: idIdx !== -1 && cols[idIdx] ? cols[idIdx] : `Row_${i}`, smiles: cols[smiIdx] || "" });
    }
    return { headers, smiles_col: headers[smiIdx], count: records.length, preview, records };
  }

  function renderBatchInputPreview(parsed, fname = "") {
    state.pendingBatchRecords = parsed.records;
    state.batchFilename = fname || "batch_input";
    $("#dropzoneFileLabel").textContent = t(`${state.batchFilename}（${parsed.count} 条已校验）`, `${state.batchFilename} (${parsed.count} validated)`);
    $("#batchReadInfo").textContent = t(`输入预览 · 共 ${parsed.count} 条（SMILES 列：${parsed.smiles_col}）`, `Input Preview · ${parsed.count} rows (SMILES: ${parsed.smiles_col})`);
    const cols = parsed.headers.slice(0, 7);
    $("#batchInputPreviewWrap").innerHTML = `<table class="data-table"><thead><tr>${cols.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${parsed.preview.map((row) => `<tr>${cols.map((c) => `<td>${esc(row[c])}</td>`).join("")}</tr>`).join("")}</tbody></table>`;
    $("#batchPreviewSection").classList.remove("hidden");
    $("#batchResultSection").classList.add("hidden");
    $("#runBatchBtn").disabled = false;
    ["#downloadXlsxBtn", "#downloadSdfBtn", "#downloadCsvBtn", "#sendToParetoBtn"].forEach((id) => $(id).classList.add("hidden"));
    updateStepper(1, 0, 12, t(`已载入 ${parsed.count} 条分子，点击「启动流水线推理」开始运行`, `Loaded ${parsed.count} molecules; click "Run Pipeline" to start`));
  }

  async function handleBatchFile(file) {
    setBatchNotice("");
    if (!file) return;
    if (file.size === 0) { setBatchNotice(t("上传文件为空。", "Uploaded file is empty."), "error"); return; }
    if (file.size > 10 * 1024 * 1024) { setBatchNotice(t("文件超过 10 MB 限制。", "File exceeds 10 MB limit."), "error"); return; }
    if (state.serverConnected) {
      try {
        const resp = await fetch(apiUrl("/api/parse_batch"), {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ filename: file.name, content_b64: arrayBufferToBase64(await file.arrayBuffer()) }),
        });
        const j = await resp.json();
        if (!resp.ok || !j.ok) { setBatchNotice(j.error || t("解析失败", "Parse failed"), "error"); return; }
        renderBatchInputPreview(j, file.name);
      } catch (err) { setBatchNotice(t(`解析失败：${err.message}`, `Parse failed: ${err.message}`), "error"); }
      return;
    }
    try {
      const lower = file.name.toLowerCase();
      if (lower.endsWith(".xlsx")) renderBatchInputPreview(await parseXlsxClient(await file.arrayBuffer()), file.name);
      else if (lower.endsWith(".csv") || lower.endsWith(".txt")) renderBatchInputPreview(parseCsvClient(await file.text()), file.name);
      else setBatchNotice(t("离线纯浏览器模式支持 .xlsx 与 .csv；解析 .sdf 结构文件请启动本地服务。", "Offline browser mode supports .xlsx and .csv; start the local server to parse .sdf files."), "warn");
    } catch (err) { setBatchNotice(err.message, "error"); }
  }

  function renderBatchResultTable() {
    const valid = state.batchValid, invalid = state.batchInvalid;
    $("#batchDoneBanner").textContent = t(`流水线结果 · 有效 ${valid.length} 条 / 无效 ${invalid.length} 条`, `Pipeline Results · ${valid.length} Valid / ${invalid.length} Invalid`);
    $("#batchResultTableWrap").innerHTML = valid.length
      ? `<table class="data-table"><thead><tr><th>${t("编号", "ID")}</th><th>${t("PBT 概率", "PBT Score")}</th><th>${t("分类信号", "Signal")}</th><th>CatBoost/GBDT</th><th>D-MPNN</th><th>Trans.</th><th>${t("AD 相似度", "AD Sim")}</th><th>|p−0.581|</th><th>${t("分层", "Tier")}</th><th>Ring-F</th></tr></thead><tbody>
          ${valid.slice(0, 30).map((r, idx) => `<tr class="clickable" data-bidx="${idx}">
            <td class="nowrap"><code>${esc(r.id)}</code></td>
            <td class="nowrap"><strong>${pct(r.gate_score)}</strong></td>
            <td class="nowrap"><span class="badge ${r.prediction ? "badge-red" : "badge-green"}">${r.prediction ? t("阳性", "Pos") : t("阴性", "Neg")}</span></td>
            <td class="mono-sm">${fmt(r.catboost, 3)}</td><td class="mono-sm">${fmt(r.dmpnn, 3)}</td><td class="mono-sm">${fmt(r.transformer, 3)}</td>
            <td class="nowrap">${fmt(r.ad_similarity, 3)} (${esc(r.ad_status)})</td>
            <td class="mono-sm">${fmt(r.threshold_distance, 3)}</td>
            <td class="nowrap">Tier ${r.review_tier}</td>
            <td class="nowrap">${r.is_ring_f ? (r.ring_f_both03 ? `<span class="badge badge-green">${t("覆盖✓", "Cov ✓")}</span>` : `<span class="badge badge-red">${t("缺口", "Gap")}</span>`) : "—"}</td>
          </tr>`).join("")}
        </tbody></table>`
      : `<p class="muted-text" style="padding:12px;">${t("暂无有效预测记录。", "No valid predictions.")}</p>`;
    $$("#batchResultTableWrap tr.clickable").forEach((tr) => tr.addEventListener("click", () => {
      const r = valid[Number(tr.dataset.bidx)];
      if (!r) return;
      switchTab("workbench");
      $("#smilesInput").value = r.canonical_smiles || r.input_smiles;
      renderPresets("");
      runSingleQuery(r.canonical_smiles || r.input_smiles);
    }));
  }

  function finishBatchRender(valid, invalid, sha = "d7e2353fcdfd") {
    state.batchValid = valid;
    state.batchInvalid = invalid;
    state.batchSha = sha;
    updateStepper(5, 5, 100, t(`流水线完成：有效 ${valid.length} 条 · 无效 ${invalid.length} 条`, `Pipeline complete: ${valid.length} valid · ${invalid.length} invalid`));
    $("#batchSnapshotText").textContent = `Model: PBT-current-primary-20260904 · SHA-256: ${sha} · ${valid.length} Valid / ${invalid.length} Invalid`;
    ["#downloadXlsxBtn", "#downloadCsvBtn", "#sendToParetoBtn"].forEach((id) => $(id).classList.remove("hidden"));
    if (state.serverConnected) $("#downloadSdfBtn").classList.remove("hidden");
    if (valid.length) $("#spaceBatchDsBtn").classList.remove("hidden");
    renderBatchResultTable();
    $("#batchResultSection").classList.remove("hidden");
  }

  async function executeBatchPipeline() {
    if (!state.pendingBatchRecords.length) return;
    setBatchNotice("");
    $("#runBatchBtn").disabled = true;

    if (state.serverConnected && state.liveAvailable) {
      try {
        updateStepper(1, 0, 15, t("正在创建异步作业并进入 RDKit 标准化…", "Creating async job & starting RDKit standardization…"));
        const createResp = await fetch(apiUrl("/api/jobs"), {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ records: state.pendingBatchRecords, lang: state.lang }),
        });
        const cj = await createResp.json();
        if (!createResp.ok || !cj.ok) throw new Error(cj.error || t("作业创建失败", "Job creation failed"));

        await new Promise((resolve, reject) => {
          const es = new EventSource(apiUrl(`/api/jobs/${cj.job_id}/stream`));
          es.onmessage = (evt) => {
            const msg = JSON.parse(evt.data);
            const p = msg.total ? Math.round(15 + (msg.done / msg.total) * 80) : 50;
            updateStepper(msg.stage, Math.max(0, msg.stage - 1), p, msg.message);
            if (msg.status === "done") {
              es.close();
              finishBatchRender(msg.valid || [], msg.invalid || [], msg.sha256);
              resolve();
            } else if (msg.status === "error") {
              es.close();
              reject(new Error(msg.message));
            }
          };
          es.onerror = () => { es.close(); reject(new Error(t("SSE 连接中断", "SSE connection interrupted"))); };
        });
        $("#runBatchBtn").disabled = false;
        return;
      } catch (err) {
        setBatchNotice(t(`SSE 流水线失败（${err.message}），正在回退至浏览器模式…`, `SSE pipeline failed (${err.message}); falling back to browser mode…`), "warn");
      }
    }

    const recs = state.pendingBatchRecords;
    updateStepper(1, 0, 20, t("1/5 正在解析有机分子图与去盐标准化…", "1/5 Parsing molecular graphs & desalting…"));
    await new Promise((r) => setTimeout(r, 120));
    updateStepper(2, 1, 45, t(`2/5 浏览器实时推理 ${recs.length} 条分子…`, `2/5 Running browser inference on ${recs.length} molecules…`));
    await new Promise((r) => setTimeout(r, 100));

    const valid = [], invalid = [];
    recs.forEach((rec) => {
      const hit = s127ByKey.get(rec.smiles) || s127ByKey.get(rec.smiles.toLowerCase()) || s127ByKey.get(rec.id.toLowerCase());
      if (hit) {
        const isPos = hit.gate >= 0.581 ? 1 : 0;
        valid.push({
          row: rec.row, id: rec.id, input_smiles: rec.smiles, canonical_smiles: hit.smi, formula: hit.formula || "", scaffold: hit.scaf || "",
          gate_score: hit.gate, prediction: isPos, prediction_label: isPos ? "Positive (>=0.581)" : "Negative (<0.581)",
          catboost: hit.cb, dmpnn: hit.dmpnn, transformer: hit.trans, stacking: hit.stack,
          ad_status: hit.ad, ad_similarity: hit.sim, threshold_distance: hit.tdist, branch_sd: hit.bsd, seed_sd: hit.ssd,
          flags: hit.flags.join(";") || "none", review_tier: hit.tier, is_ring_f: hit.rf,
          ring_f_both03: hit.rf ? hit.rf_cov.both03 : "", ring_f_p03: hit.rf ? hit.rf_cov.p03 : 0, ring_f_g03: hit.rf ? hit.rf_cov.g03 : 0,
          recommendation: buildRecommendation(hit.gate, hit.ad, hit.flags, isPos),
        });
      } else if (HAS_BROWSER_ENGINE) {
        try {
          const res = window.PBTBrowserEngine.predictOffline(rec.smiles, window.PBT_BROWSER_GBDT);
          valid.push({
            row: rec.row, id: rec.id, input_smiles: rec.smiles, canonical_smiles: res.canonical_smiles, formula: res.formula, scaffold: "",
            gate_score: Number(res.probability.toFixed(4)), prediction: res.prediction, prediction_label: res.prediction ? "Positive (>=0.581)" : "Negative (<0.581)",
            catboost: Number(res.probability.toFixed(4)), dmpnn: "", transformer: "", stacking: "",
            ad_status: res.ad_status, ad_similarity: Number(res.ad_similarity.toFixed(4)), threshold_distance: Number(res.threshold_distance.toFixed(4)),
            branch_sd: "", seed_sd: "", flags: res.flags.join(";") || "none", review_tier: res.review_tier,
            is_ring_f: res.ring_f.is_ring_f, ring_f_both03: res.ring_f.is_ring_f ? res.ring_f.both03 : "",
            ring_f_p03: res.ring_f.p03 || 0, ring_f_g03: res.ring_f.g03 || 0,
            recommendation: buildRecommendation(res.probability, res.ad_status, res.flags, res.prediction),
          });
        } catch (err) {
          invalid.push({ row: rec.row, id: rec.id, input_smiles: rec.smiles, error: `Invalid SMILES: ${err.message}` });
        }
      }
    });
    updateStepper(4, 3, 85, t("4/5 完成 AD 相似度、环氟覆域与局部特征归因…", "4/5 Completed AD similarity, Ring-F coverage & local SHAP…"));
    await new Promise((r) => setTimeout(r, 120));
    finishBatchRender(valid, invalid);
    $("#runBatchBtn").disabled = false;
  }

  async function downloadServerFile(endpoint, filename) {
    try {
      const resp = await fetch(apiUrl(endpoint), {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({ valid: state.batchValid, invalid: state.batchInvalid, lang: state.lang }),
      });
      if (!resp.ok) throw new Error(t("导出失败", "Export failed"));
      const a = document.createElement("a");
      a.href = URL.createObjectURL(await resp.blob());
      a.download = filename;
      a.click();
      URL.revokeObjectURL(a.href);
    } catch (err) { setBatchNotice(t(`导出失败：${err.message}`, `Export failed: ${err.message}`), "error"); }
  }

  // ==================== TAB 3: PARETOMOL SYNCHRONIZED CHEMICAL SPACE ====================
  function getActiveSpaceRows() {
    if (state.spaceDataset === "batch" && state.batchValid.length) {
      return state.batchValid.map((r, i) => ({
        id: r.id, abbr: r.id, name: r.formula || r.id, cas: "", smi: r.canonical_smiles || r.input_smiles,
        gate: Number(r.gate_score) || 0, sim: Number(r.ad_similarity) || 0, ad: r.ad_status || "AD-in",
        tdist: Number(r.threshold_distance) || Math.abs((Number(r.gate_score) || 0) - 0.581),
        tier: Number(r.review_tier) || 4, flags: r.flags && r.flags !== "none" ? String(r.flags).split(";") : [],
        rf: !!r.is_ring_f, rf_cov: { p03: r.ring_f_p03 || 0, g03: r.ring_f_g03 || 0, both03: !!r.ring_f_both03, p05: 0, g05: 0 },
        cb: Number(r.catboost) || Number(r.gate_score) || 0, dmpnn: Number(r.dmpnn) || 0, trans: Number(r.transformer) || 0,
        scaf: r.scaffold || "", rrank: i + 1, isBatch: true,
      }));
    }
    return DATA.s127;
  }

  function getFilteredSpaceRows() {
    const q = state.s127Search.trim().toLowerCase();
    let arr = getActiveSpaceRows().filter((r) => {
      if (r.gate < state.minGate) return false;
      if (r.sim < state.minAd) return false;
      if (state.ringFOnly && !r.rf) return false;
      if (state.flagFreeOnly && r.flags && r.flags.length > 0) return false;
      if (state.selectedScaffold !== null && (r.scaf || "") !== state.selectedScaffold) return false;
      if (q && !`${r.id} s127-${r.id} ${r.abbr || ""} ${r.name || ""} ${r.cas || ""} ${r.smi}`.toLowerCase().includes(q)) return false;
      return true;
    }).slice();
    if (state.s127Sort === "rrank") arr.sort((a, b) => (a.rrank || 9999) - (b.rrank || 9999));
    else if (state.s127Sort === "gate_desc") arr.sort((a, b) => b.gate - a.gate);
    else if (state.s127Sort === "tdist_asc") arr.sort((a, b) => a.tdist - b.tdist);
    else if (state.s127Sort === "sim_asc") arr.sort((a, b) => a.sim - b.sim);
    return arr;
  }

  function computeParetoFrontier(rows) {
    const sorted = rows.slice().sort((a, b) => b.sim - a.sim || b.gate - a.gate);
    const front = [];
    let bestGate = -1;
    for (const r of sorted) {
      if (r.gate > bestGate + 1e-6) { front.push(r); bestGate = r.gate; }
    }
    return front.sort((a, b) => a.sim - b.sim);
  }

  function renderSpaceKpis() {
    const all = getActiveSpaceRows();
    const isB = state.spaceDataset === "batch" && state.batchValid.length;
    const t1 = all.filter((r) => r.tier === 1).length;
    const rf = all.filter((r) => r.rf).length;
    const rfBoth = all.filter((r) => r.rf && r.rf_cov && r.rf_cov.both03).length;
    const cards = [
      { n: String(all.length), l: isB ? t("批量有效分子", "Batch Molecules") : t("S127 可用液晶单体", "S127 Evaluable LCMs"), s: isB ? t("用户上传清单", "Uploaded batch") : "of 1,173 LCMs", cls: "primary" },
      { n: String(t1), l: t("Tier 1 优先工作层", "Tier 1 Priority Set"), s: "AD-in · Flag-free · ≥0.80", cls: "teal" },
      { n: String(rf), l: t("Ring-F 环氟化学型", "Ring-F Chemotype"), s: isB ? t("批量检出环氟物", "Detected Ring-F") : "AD-in: 309 / 547", cls: "amber" },
      { n: `${rfBoth} / 0`, l: t("环氟双类参考覆盖", "Ring-F Dual-Class Cov"), s: t("≥0.30 / ≥0.50 同型邻居", "≥0.30 / ≥0.50 analogs"), cls: "crimson" },
    ];
    $("#s127Kpis").innerHTML = cards.map((c) => `
      <div class="kpi-card">
        <div class="kpi-badge-num ${c.cls}">${esc(c.n)}</div>
        <div class="kpi-meta"><div class="kl">${esc(c.l)}</div><div class="kn">${esc(c.s)}</div></div>
      </div>`).join("");
  }

  function renderMurckoScaffolds() {
    const all = getActiveSpaceRows();
    const counts = new Map();
    all.forEach((r) => { const k = r.scaf || ""; counts.set(k, (counts.get(k) || 0) + 1); });
    const top = Array.from(counts.entries()).sort((a, b) => b[1] - a[1]).slice(0, 7);
    const maxC = top[0] ? top[0][1] : 1;
    $("#clearScaffoldBtn").classList.toggle("hidden", state.selectedScaffold === null);
    $("#murckoBars").innerHTML = top.map(([scaf, cnt]) => `
      <div class="murcko-item ${state.selectedScaffold === scaf ? "active" : ""}" data-scaf="${esc(scaf)}" title="${esc(scaf || "Acyclic")}">
        <div style="overflow:hidden;">
          <div style="white-space:nowrap;overflow:hidden;text-overflow:ellipsis;font-weight:600;">${esc(friendlyScaffold(scaf))}</div>
          <div class="murcko-bar-bg"><div class="murcko-bar-fill" style="width:${(cnt / maxC * 100).toFixed(1)}%"></div></div>
        </div>
        <span class="mono-sm" style="text-align:right;font-weight:700;">${cnt}</span>
      </div>`).join("");
    $$("#murckoBars .murcko-item").forEach((el) => el.addEventListener("click", () => {
      const sc = el.dataset.scaf;
      state.selectedScaffold = state.selectedScaffold === sc ? null : sc;
      state.s127Page = 1;
      renderSpaceAll();
    }));
  }

  let scatterPointsCache = [];
  function drawSpaceScatter() {
    const canvas = $("#s127Canvas");
    if (!canvas) return;
    const all = getActiveSpaceRows();
    const filtered = getFilteredSpaceRows();
    const filteredSet = new Set(filtered);
    const pareto = state.showPareto ? computeParetoFrontier(filtered) : [];
    const paretoSet = new Set(pareto);

    $("#spaceCountSub").textContent = t(
      `当前筛选命中 ${filtered.length} / ${all.length} 条 · 悬停预览 2D 分子 · 点击联动右侧检查器`,
      `Matched ${filtered.length} / ${all.length} compounds · Hover for 2D preview · Click to inspect`
    );

    const dpr = window.devicePixelRatio || 1;
    const cssW = Math.max(340, canvas.parentElement.clientWidth || 620), cssH = 420;
    canvas.width = Math.round(cssW * dpr); canvas.height = Math.round(cssH * dpr);
    canvas.style.width = cssW + "px"; canvas.style.height = cssH + "px";
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, cssW, cssH);

    const pad = { l: 50, r: 20, t: 18, b: 40 }, pw = cssW - pad.l - pad.r, ph = cssH - pad.t - pad.b;
    const xOf = (sim) => pad.l + Math.max(0, Math.min(1, sim)) * pw;
    const yOf = (g) => pad.t + (1 - Math.max(0, Math.min(1, g))) * ph;

    ctx.fillStyle = isDark() ? "rgba(20, 184, 166, 0.10)" : "rgba(13, 148, 136, 0.08)";
    ctx.fillRect(xOf(0.30), yOf(1.0), xOf(1.0) - xOf(0.30), yOf(0.80) - yOf(1.0));
    ctx.fillStyle = isDark() ? "rgba(248, 113, 113, 0.08)" : "rgba(197, 34, 34, 0.045)";
    ctx.fillRect(xOf(0.0), yOf(1.0), xOf(0.30) - xOf(0.0), yOf(0.80) - yOf(1.0));

    ctx.strokeStyle = cGrid(); ctx.lineWidth = 1;
    [0.2, 0.4, 0.6, 0.8, 1.0].forEach((v) => {
      ctx.beginPath(); ctx.moveTo(pad.l, yOf(v)); ctx.lineTo(cssW - pad.r, yOf(v)); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(xOf(v), pad.t); ctx.lineTo(xOf(v), cssH - pad.b); ctx.stroke();
    });
    ctx.strokeStyle = cInk3(); ctx.lineWidth = 1.1;
    ctx.beginPath(); ctx.moveTo(pad.l, pad.t); ctx.lineTo(pad.l, cssH - pad.b); ctx.lineTo(cssW - pad.r, cssH - pad.b); ctx.stroke();

    ctx.save(); ctx.setLineDash([5, 4]);
    ctx.strokeStyle = cPri(); ctx.beginPath(); ctx.moveTo(xOf(0.30), pad.t); ctx.lineTo(xOf(0.30), cssH - pad.b); ctx.stroke();
    ctx.strokeStyle = "#d97706"; ctx.beginPath(); ctx.moveTo(pad.l, yOf(0.80)); ctx.lineTo(cssW - pad.r, yOf(0.80)); ctx.stroke();
    ctx.strokeStyle = cInk3(); ctx.beginPath(); ctx.moveTo(pad.l, yOf(0.581)); ctx.lineTo(cssW - pad.r, yOf(0.581)); ctx.stroke();
    ctx.restore();

    ctx.fillStyle = cTeal(); ctx.font = "700 10.5px -apple-system, sans-serif"; ctx.textAlign = "right";
    ctx.fillText(t("Tier 1 高置信审查区", "Tier 1 Priority Zone"), cssW - pad.r - 8, yOf(0.95));

    ctx.fillStyle = cInk3(); ctx.font = "10.5px monospace"; ctx.textAlign = "center";
    [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach((v) => ctx.fillText(v.toFixed(1), xOf(v), cssH - pad.b + 15));
    ctx.textAlign = "right";
    [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach((v) => ctx.fillText(v.toFixed(1), pad.l - 7, yOf(v) + 4));
    ctx.fillStyle = cInk2(); ctx.font = "600 11px -apple-system, sans-serif"; ctx.textAlign = "center";
    ctx.fillText("Nearest Dev Similarity (AD)", pad.l + pw / 2, cssH - 6);
    ctx.save(); ctx.translate(14, pad.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.fillText("Anchored Gate Probability", 0, 0); ctx.restore();

    if (state.showPareto && pareto.length >= 2) {
      ctx.save();
      ctx.beginPath();
      pareto.forEach((r, i) => {
        const px = xOf(r.sim), py = yOf(r.gate);
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      });
      ctx.strokeStyle = cTeal(); ctx.lineWidth = 2; ctx.setLineDash([4, 3]); ctx.stroke();
      ctx.restore();
    }

    const tierCols = { 1: cTeal(), 2: "#d97706", 3: cRed(), 4: "#94a3b8" };
    scatterPointsCache = [];
    all.forEach((r) => {
      const active = filteredSet.has(r);
      const px = xOf(r.sim), py = yOf(r.gate);
      let col = tierCols[r.tier] || "#94a3b8", rad = r.tier === 4 ? 3.0 : 3.7, alpha = active ? 0.80 : 0.10;
      if (state.scatterMode === "ringf") {
        if (r.rf && r.rf_cov && r.rf_cov.both03) { col = "#16a34a"; rad = 5.4; alpha = active ? 0.96 : 0.14; }
        else if (r.rf) { col = cRed(); rad = 3.5; alpha = active ? 0.78 : 0.10; }
        else { col = "#94a3b8"; rad = 2.8; alpha = active ? 0.45 : 0.08; }
      }
      if (paretoSet.has(r) && active) { rad = Math.max(rad, 5.0); alpha = 0.98; }
      ctx.globalAlpha = alpha;
      ctx.fillStyle = col;
      ctx.beginPath(); ctx.arc(px, py, rad, 0, Math.PI * 2); ctx.fill();
      if (paretoSet.has(r) && active) {
        ctx.strokeStyle = isDark() ? "#ffffff" : "#0f242d";
        ctx.lineWidth = 1.4;
        ctx.stroke();
      }
      if (active) scatterPointsCache.push({ px, py, r });
    });
    ctx.globalAlpha = 1;

    const sel = state.selectedCompound;
    if (sel && filteredSet.has(sel)) {
      const sx = xOf(sel.sim), sy = yOf(sel.gate);
      ctx.beginPath(); ctx.arc(sx, sy, 9.5, 0, Math.PI * 2);
      ctx.strokeStyle = cPri(); ctx.lineWidth = 2.2; ctx.stroke();
      ctx.beginPath(); ctx.arc(sx, sy, 4.8, 0, Math.PI * 2);
      ctx.fillStyle = cTeal(); ctx.fill();
    }

    $("#scatterLegend").innerHTML = state.scatterMode === "tier"
      ? `<span class="leg-item"><span class="leg-dot" style="background:${cTeal()}"></span>${t("Tier 1 域内无标记", "Tier 1 AD-in Flag-Free")}</span>
         <span class="leg-item"><span class="leg-dot" style="background:#d97706"></span>${t("Tier 2 有标记", "Tier 2 Flagged")}</span>
         <span class="leg-item"><span class="leg-dot" style="background:${cRed()}"></span>${t("Tier 3 域外高分", "Tier 3 AD-out High")}</span>
         <span class="leg-item"><span class="leg-dot" style="background:#94a3b8"></span>${t("低于 0.80", "Below 0.80")}</span>
         ${state.showPareto ? `<span class="leg-item"><span class="leg-dot" style="border:2px solid ${cInk()};background:${cTeal()}"></span>${t("帕累托前沿", "Pareto Frontier")} (${pareto.length})</span>` : ""}`
      : `<span class="leg-item"><span class="leg-dot" style="background:#16a34a"></span>${t("Ring-F 双类覆盖 ≥0.30", "Ring-F Dual-Class ≥0.30")}</span>
         <span class="leg-item"><span class="leg-dot" style="background:${cRed()}"></span>${t("Ring-F 单边缺口", "Ring-F Coverage Gap")}</span>
         <span class="leg-item"><span class="leg-dot" style="background:#94a3b8"></span>${t("非环氟结构", "Non-Ring-F")}</span>`;
  }

  function renderSpaceInspector(r) {
    state.selectedCompound = r;
    const body = $("#spaceInspectorBody");
    if (!r) { body.innerHTML = `<p class="muted-text">${t("点击散点或列表任意分子即可联动预览。", "Click any point or table row to preview.")}</p>`; return; }
    let svgHtml = "";
    if (HAS_BROWSER_ENGINE) {
      try { svgHtml = window.PBTBrowserEngine.renderSmiles2DSvg(window.PBTBrowserEngine.parseSmilesSingle(r.smi)); } catch (_) {}
    }
    const rfBadge = r.rf
      ? `<span class="badge ${r.rf_cov?.both03 ? "badge-green" : "badge-amber"}" style="justify-content:center;padding:6px 10px;">${t("Ring-F 双类邻居", "Ring-F Neighbors")}: +${r.rf_cov?.p03 || 0} pos / −${r.rf_cov?.g03 || 0} neg</span>`
      : `<span class="badge badge-slate" style="justify-content:center;padding:6px 10px;">${t("非环氟结构", "Non-Ring-F")}</span>`;
    body.innerHTML = `
      <div>
        <strong style="font-size:15px;">${r.isBatch ? esc(r.id) : `S127-${r.id}`}</strong>
        <span class="muted-text" style="font-size:12px;margin-left:6px;">${esc(r.abbr || "")}</span>
        <div class="muted-text mono-sm" style="margin-top:2px;">${r.cas ? `CAS: ${esc(r.cas)}` : esc(r.name || "")}</div>
      </div>
      <div class="insp-svg-box">${svgHtml || '<span class="muted-text">2D Structure</span>'}</div>
      <div style="display:flex;justify-content:space-between;align-items:center;">
        <span style="font-size:20px;font-weight:800;font-family:var(--mono);color:${r.gate >= 0.80 ? vRed : vTeal};">${pct(r.gate)}</span>
        <span class="badge ${r.ad === "AD-in" ? "badge-teal" : "badge-red"}">${r.ad} · ${fmt(r.sim, 3)}</span>
        <span class="badge badge-slate">Tier ${r.tier}</span>
      </div>
      ${rfBadge}
      <div style="display:flex;flex-direction:column;gap:6px;margin-top:4px;">
        <div class="insp-mini-bar"><span>CatBoost</span><div class="insp-track"><div class="insp-fill" style="width:${(r.cb * 100).toFixed(0)}%"></div></div><span class="mono-sm">${fmt(r.cb, 2)}</span></div>
        ${r.dmpnn ? `<div class="insp-mini-bar"><span>D-MPNN</span><div class="insp-track"><div class="insp-fill" style="width:${(r.dmpnn * 100).toFixed(0)}%"></div></div><span class="mono-sm">${fmt(r.dmpnn, 2)}</span></div>` : ""}
        ${r.trans ? `<div class="insp-mini-bar"><span>Transformer</span><div class="insp-track"><div class="insp-fill" style="width:${(r.trans * 100).toFixed(0)}%"></div></div><span class="mono-sm">${fmt(r.trans, 2)}</span></div>` : ""}
      </div>
      <button class="btn btn-primary btn-sm btn-block" id="openInWorkbenchBtn" type="button" style="margin-top:6px;">${t("在 3D 工作台深度分析 →", "Inspect in 3D Workbench →")}</button>`;

    $("#openInWorkbenchBtn").addEventListener("click", () => {
      switchTab("workbench");
      $("#smilesInput").value = r.smi;
      renderPresets("");
      if (!r.isBatch && s127ById.has(r.id)) showS127Result(s127ById.get(r.id));
      else runSingleQuery(r.smi);
      window.scrollTo({ top: 0, behavior: "smooth" });
    });
  }

  function renderSpaceTable() {
    const filtered = getFilteredSpaceRows();
    const totalPages = Math.max(1, Math.ceil(filtered.length / state.s127PageSize));
    if (state.s127Page > totalPages) state.s127Page = 1;
    const rows = filtered.slice((state.s127Page - 1) * state.s127PageSize, state.s127Page * state.s127PageSize);
    $("#tableCountText").textContent = t(`联动命中 ${filtered.length} / ${getActiveSpaceRows().length} 条`, `Matched ${filtered.length} / ${getActiveSpaceRows().length} rows`);
    $("#s127Pager").textContent = `${state.s127Page} / ${totalPages}`;
    $("#prevPageBtn").disabled = state.s127Page <= 1;
    $("#nextPageBtn").disabled = state.s127Page >= totalPages;

    $("#s127TableWrap").innerHTML = `<table class="data-table"><thead><tr><th>ID</th><th>${t("缩写 / 名称", "Abbr / Name")}</th><th>${t("PBT 概率", "PBT Score")}</th><th>|p−0.581|</th><th>${t("AD 相似度", "AD Sim")}</th><th>${t("分层", "Tier")}</th><th>Ring-F</th><th>${t("骨架", "Scaffold")}</th></tr></thead><tbody>
      ${rows.map((r, idx) => `<tr class="clickable" data-ridx="${idx}">
        <td class="nowrap"><code>${r.isBatch ? esc(r.id) : `S127-${r.id}`}</code></td>
        <td style="max-width:200px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;"><strong>${esc(r.abbr || "—")}</strong> <span class="muted-text">${esc(r.name || "")}</span></td>
        <td class="nowrap"><strong>${pct(r.gate)}</strong></td>
        <td class="mono-sm">${fmt(r.tdist, 3)}</td>
        <td class="nowrap">${fmt(r.sim, 3)} <span class="badge ${r.ad === "AD-in" ? "badge-teal" : "badge-red"}">${r.ad}</span></td>
        <td class="nowrap"><span class="badge badge-slate">Tier ${r.tier}</span></td>
        <td class="nowrap">${r.rf ? (r.rf_cov?.both03 ? `<span class="badge badge-green">${t("双类✓", "Dual ✓")}</span>` : `<span class="badge badge-red">${t("缺口", "Gap")}</span>`) : "—"}</td>
        <td style="max-width:130px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;font-size:11.8px;" class="muted-text">${esc(friendlyScaffold(r.scaf))}</td>
      </tr>`).join("")}
    </tbody></table>`;
    $$("#s127TableWrap tr.clickable").forEach((tr) => tr.addEventListener("click", () => {
      const r = rows[Number(tr.dataset.ridx)];
      if (!r) return;
      renderSpaceInspector(r);
      drawSpaceScatter();
    }));
  }

  function renderSpaceAll() {
    renderSpaceKpis();
    renderMurckoScaffolds();
    const filtered = getFilteredSpaceRows();
    if (!state.selectedCompound || !filtered.includes(state.selectedCompound)) {
      state.selectedCompound = filtered.find((r) => r.id === 69) || filtered[0] || null;
    }
    renderSpaceInspector(state.selectedCompound);
    renderSpaceTable();
    drawSpaceScatter();
  }

  function bindScatterEvents() {
    const canvas = $("#s127Canvas"), tip = $("#scatterTooltip");
    let lastTipId = null;
    const findHit = (evt) => {
      const rect = canvas.getBoundingClientRect(), mx = evt.clientX - rect.left, my = evt.clientY - rect.top;
      let best = null, bestD = 121;
      for (const p of scatterPointsCache) {
        const d = (p.px - mx) ** 2 + (p.py - my) ** 2;
        if (d < bestD) { bestD = d; best = p; }
      }
      return best;
    };
    canvas.addEventListener("mousemove", (evt) => {
      const hit = findHit(evt);
      if (!hit) { tip.classList.add("hidden"); lastTipId = null; return; }
      const r = hit.r;
      if (lastTipId !== r.id) {
        lastTipId = r.id;
        let miniSvg = "";
        if (HAS_BROWSER_ENGINE) {
          try { miniSvg = window.PBTBrowserEngine.renderSmiles2DSvg(window.PBTBrowserEngine.parseSmilesSingle(r.smi)); } catch (_) {}
        }
        tip.innerHTML = `${miniSvg ? `<div class="tt-svg">${miniSvg}</div>` : ""}
          <strong>${r.isBatch ? esc(r.id) : `S127-${r.id}`}</strong> ${esc(r.abbr || "")}<br/>
          Gate: <strong>${pct(r.gate)}</strong> · AD: <strong>${fmt(r.sim, 3)}</strong><br/>
          Tier ${r.tier}${r.rf ? ` · Ring-F (+${r.rf_cov?.p03 || 0}/−${r.rf_cov?.g03 || 0})` : ""}`;
      }
      tip.style.left = Math.min(canvas.clientWidth - 230, Math.max(8, hit.px + 14)) + "px";
      tip.style.top = Math.max(8, hit.py - 56) + "px";
      tip.classList.remove("hidden");
    });
    canvas.addEventListener("mouseleave", () => { tip.classList.add("hidden"); lastTipId = null; });
    canvas.addEventListener("click", (evt) => {
      const hit = findHit(evt);
      if (!hit) return;
      renderSpaceInspector(hit.r);
      drawSpaceScatter();
    });
  }

  function renderCases8() {
    $("#cases8Grid").innerHTML = DATA.curated_cases.map((c) => `
      <div class="case8-card" data-cid="${c.id}">
        <span class="badge ${c.tier.includes("Tier 1") ? "badge-teal" : c.tier.includes("Tier 2") ? "badge-amber" : "badge-red"}" style="align-self:flex-start;">S127-${c.id} · ${esc(c.tier.split("—")[0].trim())}</span>
        <h4 style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap;" title="${esc(c.name)}">${esc(c.name)}</h4>
        <div class="mono-sm muted-text">Gate ${pct(c.gate)} · Sim ${fmt(c.sim, 2)} (${c.ad})</div>
        <span class="badge badge-slate" style="align-self:flex-start;">${esc(c.cat.split(".")[0])}</span>
      </div>`).join("");
    $$(".case8-card").forEach((el) => el.addEventListener("click", () => {
      const rec = s127ById.get(Number(el.dataset.cid));
      if (!rec) return;
      switchTab("workbench");
      $("#smilesInput").value = rec.smi; renderPresets(""); showS127Result(rec);
      window.scrollTo({ top: 0, behavior: "smooth" });
    }));
  }

  // ==================== TAB 4: PROVENANCE AUDIT CHARTS (CSS-Var Theme-Proof!) ====================
  function renderResearchKpis() {
    const items = [
      { n: "0.982", l: t("去重主集 CatBoost AUROC", "Primary CatBoost AUROC"), s: "n = 1,087 · EPI 0.964", cls: "primary" },
      { n: "50 vs 30", l: t("等工作量错误检出", "Matched-Workload Errors"), s: t("|p−0.581| vs 警示并集", "|p−0.581| vs. Flag Union"), cls: "teal" },
      { n: "275", l: t("对称来源对照拟合", "Reciprocal Control Fits"), s: t("跨来源 0.993 → 0.886", "Cross-source 0.993 → 0.886"), cls: "amber" },
      { n: "−34.2%", l: t("实验条件 BCF RMSE", "Condition-Aware BCF RMSE"), s: t("留出集多模态正向先导", "Held-out multimodal pilot"), cls: "teal" },
    ];
    $("#researchKpis").innerHTML = items.map((c) => `<div class="kpi-card"><div class="kpi-badge-num ${c.cls}">${esc(c.n)}</div><div class="kpi-meta"><div class="kl">${esc(c.l)}</div><div class="kn">${esc(c.s)}</div></div></div>`).join("");
  }

  function renderBenchmarksChart() {
    const mKey = state.benchMetric;
    const epiP = DATA.epi_comparison.find((x) => x.cohort === "Primary filtered" && x.model.includes("EPI") && x.restriction === "Numerical outputs");
    const epiA = DATA.epi_comparison.find((x) => x.cohort === "Primary A1" && x.model.includes("EPI") && x.restriction === "Numerical outputs");
    const rows = DATA.primary_models.map((p) => ({ name: p.model, pVal: p[mKey], a1Val: (DATA.a1_models.find((x) => x.model === p.model) || {})[mKey] }));
    if (epiP) rows.push({ name: "EPI Rule Proxy", pVal: mKey === "f1" ? 0.8888 : epiP[mKey], a1Val: mKey === "f1" ? 0.4996 : (epiA ? epiA[mKey] : null) });
    const w = 900, rowH = 33, padL = 165, padR = 64, padT = 28, padB = 24, h = padT + rows.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + Math.max(0, Math.min(1, v || 0)) * pw;
    let body = `<rect x="${padL}" y="4" width="11" height="10" rx="2" fill="${vPri}"/><text x="${padL + 16}" y="13" font-size="11.5" fill="${vInk}" font-weight="600">${t("主测试集 (n=1,087)", "Primary Test (n=1,087)")}</text>
                <rect x="${padL + 170}" y="4" width="11" height="10" rx="2" fill="${vTeal}"/><text x="${padL + 186}" y="13" font-size="11.5" fill="${vInk}" font-weight="600">${t("监管级 A1 (n=35)", "Regulatory A1 (n=35)")}</text>`;
    [0, 0.25, 0.5, 0.75, 1.0].forEach((v) => { body += `<line x1="${x(v)}" y1="${padT}" x2="${x(v)}" y2="${h - padB}" stroke="${vGrid}"/><text x="${x(v)}" y="${h - 7}" text-anchor="middle" font-size="10.2" font-family="monospace" fill="${vInk3}">${v.toFixed(2)}</text>`; });
    rows.forEach((r, i) => {
      const y = padT + i * rowH, b1 = Math.max(2, (r.pVal || 0) * pw), b2 = Math.max(2, (r.a1Val || 0) * pw);
      body += `<text x="${padL - 10}" y="${y + 19}" text-anchor="end" font-size="12" fill="${vInk}" font-weight="${r.name.includes("CatBoost") || r.name.includes("Gate") ? "700" : "500"}">${esc(r.name)}</text>
        <rect x="${padL}" y="${y + 4}" width="${b1}" height="11" rx="3" fill="${vPri}"/><text x="${padL + b1 + 6}" y="${y + 13}" font-size="10.5" font-family="monospace" fill="${vPri}" font-weight="600">${fmt(r.pVal, 3)}</text>
        <rect x="${padL}" y="${y + 17}" width="${b2}" height="10" rx="3" fill="${vTeal}" opacity="0.82"/><text x="${padL + b2 + 6}" y="${y + 25}" font-size="10.5" font-family="monospace" fill="${vTeal}">${fmt(r.a1Val, 3)}</text>`;
    });
    $("#chartBenchmarks").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderSourceMatrixChart() {
    const arms = DATA.reciprocal_controls, w = 520, rowH = 42, padL = 148, padR = 46, padT = 30, padB = 24, h = padT + arms.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + Math.max(0, Math.min(1, (v - 0.80) / 0.20)) * pw;
    let body = `<rect x="${padL}" y="5" width="11" height="9" rx="2" fill="${vPri}"/><text x="${padL + 15}" y="13" font-size="11" fill="${vInk}">${t("Strempel 测试", "Strempel Test")}</text>
                <rect x="${padL + 125}" y="5" width="11" height="9" rx="2" fill="${vRed}"/><text x="${padL + 140}" y="13" font-size="11" fill="${vInk}">${t("其他来源测试", "Other Sources Test")}</text>`;
    [0.80, 0.85, 0.90, 0.95, 1.00].forEach((v) => { body += `<line x1="${x(v)}" y1="${padT}" x2="${x(v)}" y2="${h - padB}" stroke="${vGrid}"/><text x="${x(v)}" y="${h - 7}" text-anchor="middle" font-size="10" font-family="monospace" fill="${vInk3}">${v.toFixed(2)}</text>`; });
    arms.forEach((a, i) => {
      const y = padT + i * rowH, b1 = Math.max(2, x(a.strempel) - padL), b2 = Math.max(2, x(a.other) - padL);
      body += `<text x="${padL - 8}" y="${y + 22}" text-anchor="end" font-size="11.2" fill="${vInk}" font-weight="600">${esc(state.lang === "zh" ? a.arm_zh : a.arm)}</text>
        <rect x="${padL}" y="${y + 5}" width="${b1}" height="12" rx="3" fill="${vPri}"/><text x="${padL + b1 + 4}" y="${y + 15}" font-size="10.5" font-family="monospace" fill="${vPri}">${a.strempel.toFixed(3)}</text>
        <rect x="${padL}" y="${y + 20}" width="${b2}" height="12" rx="3" fill="${vRed}" opacity="0.86"/><text x="${padL + b2 + 4}" y="${y + 30}" font-size="10.5" font-family="monospace" fill="${vRed}" font-weight="700">${a.other.toFixed(3)}</text>`;
    });
    $("#chartSourceMatrix").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderWorkloadChart() {
    const rows = DATA.equal_workload, w = 520, rowH = 37, padL = 158, padR = 50, padT = 28, padB = 24, h = padT + rows.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + (v / 62) * pw;
    let body = `<rect x="${padL}" y="5" width="11" height="9" rx="2" fill="#94a3b8"/><text x="${padL + 15}" y="13" font-size="11" fill="${vInk}">${t("警示标志检出", "Flag Triage")}</text>
                <rect x="${padL + 115}" y="5" width="11" height="9" rx="2" fill="${vPri}"/><text x="${padL + 130}" y="13" font-size="11" fill="${vInk}">${t("阈值距离 |p−0.581|", "Distance |p−0.581|")}</text>`;
    [0, 15, 30, 45, 60].forEach((v) => { body += `<line x1="${x(v)}" y1="${padT}" x2="${x(v)}" y2="${h - padB}" stroke="${vGrid}"/><text x="${x(v)}" y="${h - 7}" text-anchor="middle" font-size="10" font-family="monospace" fill="${vInk3}">${v}/62</text>`; });
    rows.forEach((r, i) => {
      const y = padT + i * rowH, b1 = Math.max(2, (r.flag_errors / 62) * pw), b2 = Math.max(2, (r.distance_errors / 62) * pw);
      body += `<text x="${padL - 8}" y="${y + 17}" text-anchor="end" font-size="11" fill="${vInk}" font-weight="${r.flag === "Any flag" ? "700" : "500"}">${esc(state.lang === "zh" ? r.flag_zh : r.flag)}</text>
        <text x="${padL - 8}" y="${y + 29}" text-anchor="end" font-size="9.6" fill="${vInk3}">n=${r.workload}</text>
        <rect x="${padL}" y="${y + 4}" width="${b1}" height="11" rx="2.5" fill="#94a3b8"/><text x="${padL + b1 + 4}" y="${y + 13}" font-size="10.5" font-family="monospace" fill="${vInk2}">${r.flag_errors}</text>
        <rect x="${padL}" y="${y + 18}" width="${b2}" height="11" rx="2.5" fill="${vPri}"/><text x="${padL + b2 + 4}" y="${y + 27}" font-size="10.5" font-family="monospace" fill="${vPri}" font-weight="700">${r.distance_errors}</text>`;
    });
    $("#chartWorkload").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderSuChart() {
    const rows = DATA.su_top50.slice().sort((a, b) => b.hits - a.hits), w = 520, rowH = 30, padL = 145, padR = 52, padT = 18, padB = 24, h = padT + rows.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + (v / 50) * pw;
    let body = `<rect x="${x(30)}" y="${padT}" width="${x(38) - x(30)}" height="${h - padT - padB}" fill="rgba(217,119,6,0.12)"/>
      <line x1="${x(33.7)}" y1="${padT}" x2="${x(33.7)}" y2="${h - padB}" stroke="${vAmber}" stroke-width="1.4" stroke-dasharray="4,3"/>
      <text x="${x(33.7)}" y="12" text-anchor="middle" font-size="10" fill="${vAmber}" font-weight="600">${t("分层随机 33.7 [30–38]", "Stratified 33.7 [30–38]")}</text>
      <line x1="${x(12.2)}" y1="${padT}" x2="${x(12.2)}" y2="${h - padB}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="3,3"/>
      <text x="${x(12.2)}" y="12" text-anchor="middle" font-size="10" fill="${vInk3}">${t("均匀 12.2", "Uniform 12.2")}</text>`;
    rows.forEach((r, i) => {
      const y = padT + i * rowH, bw = Math.max(2, (r.hits / 50) * pw), col = r.hits >= 35 ? vPri : (r.hits >= 20 ? vTeal : "#94a3b8");
      body += `<text x="${padL - 8}" y="${y + 18}" text-anchor="end" font-size="11.2" fill="${vInk}">${esc(r.ranking)}</text>
        <rect x="${padL}" y="${y + 6}" width="${bw}" height="16" rx="3" fill="${col}"/>
        <text x="${padL + bw + 5}" y="${y + 18}" font-size="11" font-family="monospace" font-weight="700" fill="${vInk}" style="paint-order:stroke;stroke:${vSurf};stroke-width:4px;stroke-linejoin:round;">${r.hits}/50</text>`;
    });
    $("#chartSuTop50").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderDslChart() {
    const items = DATA.canadian_dsl.filter((x) => x.model === "CatBoost").map((x) => ({ label: state.lang === "zh" ? x.cohort_zh : x.cohort, v: x.auroc, ci: x.ci, col: vPri }));
    items.push({ label: state.lang === "zh" ? "反向 → ECHA A1 (n=91)" : "Reverse → ECHA A1 (n=91)", v: DATA.canadian_reverse.auroc, ci: DATA.canadian_reverse.ci, col: vRed });
    const w = 520, rowH = 35, padL = 210, padR = 52, padT = 12, padB = 24, h = padT + items.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + Math.max(0, Math.min(1, (v - 0.40) / 0.60)) * pw;
    let body = "";
    [0.5, 0.6, 0.7, 0.8, 0.9, 1.0].forEach((v) => { body += `<line x1="${x(v)}" y1="${padT}" x2="${x(v)}" y2="${h - padB}" stroke="${v === 0.5 ? vRed : vGrid}" stroke-dasharray="${v === 0.5 ? "3,3" : ""}"/><text x="${x(v)}" y="${h - 7}" text-anchor="middle" font-size="10" font-family="monospace" fill="${vInk3}">${v.toFixed(1)}</text>`; });
    items.forEach((it, i) => {
      const y = padT + i * rowH;
      body += `<text x="${padL - 8}" y="${y + 20}" text-anchor="end" font-size="10.8" fill="${vInk}">${esc(it.label)}</text>
        <line x1="${x(it.ci[0])}" y1="${y + 16}" x2="${x(it.ci[1])}" y2="${y + 16}" stroke="${it.col}" stroke-width="2.4"/>
        <circle cx="${x(it.v)}" cy="${y + 16}" r="4.8" fill="${it.col}"/>
        <text x="${x(it.ci[1]) + 5}" y="${y + 20}" font-size="10.5" font-family="monospace" font-weight="600" fill="${it.col}">${it.v.toFixed(3)}</text>`;
    });
    $("#chartDsl").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderGlobalShapChart() {
    const items = DATA.shap_top15, w = 520, rowH = 23, padL = 110, padR = 54, padT = 8, padB = 22, h = padT + items.length * rowH + padB, pw = w - padL - padR, maxV = items[0].current;
    let body = "";
    items.forEach((s, i) => {
      const y = padT + i * rowH, bw = Math.max(2, (s.current / maxV) * pw), col = s.type === "RDKit_descriptor" ? vPri : vTeal;
      body += `<g><title>${esc(s.feature)} ${s.smarts ? "(" + s.smarts + ")" : ""}</title>
        <text x="${padL - 8}" y="${y + 15}" text-anchor="end" font-size="10.8" font-family="monospace" fill="${vInk}">${esc(s.feature)}</text>
        <rect x="${padL}" y="${y + 4}" width="${bw}" height="14" rx="3" fill="${col}" opacity="0.88"/>
        <text x="${padL + bw + 5}" y="${y + 15}" font-size="10.2" font-family="monospace" fill="${vInk2}">${s.current.toFixed(3)}</text></g>`;
    });
    body += `<text x="${padL}" y="${h - 5}" font-size="10" fill="${vInk3}">${t("主色：RDKit 描述符 · 翠青：MACCS 结构键", "Primary: RDKit Descriptors · Teal: MACCS Keys")}</text>`;
    $("#chartGlobalShap").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderSimStrataChart() {
    const bins = ["<0.30", "0.30-<0.50", "0.50-<0.70", ">=0.70"], a1N = { "<0.30": 3, "0.30-<0.50": 10, "0.50-<0.70": 8, ">=0.70": 14 };
    const w = 520, rowH = 46, padL = 120, padR = 52, padT = 28, padB = 24, h = padT + bins.length * rowH + padB, pw = w - padL - padR;
    const x = (v) => padL + Math.max(0, Math.min(1, v)) * pw;
    let body = `<rect x="${padL}" y="5" width="11" height="9" rx="2" fill="${vPri}"/><text x="${padL + 15}" y="13" font-size="11" fill="${vInk}">CatBoost MCC</text>
                <rect x="${padL + 115}" y="5" width="11" height="9" rx="2" fill="#94a3b8"/><text x="${padL + 130}" y="13" font-size="11" fill="${vInk}">Morgan kNN</text>`;
    [0, 0.25, 0.5, 0.75, 1.0].forEach((v) => { body += `<line x1="${x(v)}" y1="${padT}" x2="${x(v)}" y2="${h - padB}" stroke="${vGrid}"/><text x="${x(v)}" y="${h - 7}" text-anchor="middle" font-size="10" font-family="monospace" fill="${vInk3}">${v.toFixed(2)}</text>`; });
    bins.forEach((b, i) => {
      const cb = DATA.sim_strata.find((s) => s.stratum === b && s.model === "CatBoost"), knn = DATA.sim_strata.find((s) => s.stratum === b && s.model === "Morgan kNN");
      const y = padT + i * rowH, b1 = cb.mcc * pw, b2 = knn.mcc * pw;
      body += `<text x="${padL - 8}" y="${y + 18}" text-anchor="end" font-size="11.2" font-weight="600" fill="${vInk}">${esc(b)}</text>
        <text x="${padL - 8}" y="${y + 31}" text-anchor="end" font-size="9.6" fill="${vInk3}">n=${cb.n} (A1=${a1N[b]})</text>
        <rect x="${padL}" y="${y + 5}" width="${b1}" height="12" rx="3" fill="${vPri}"/><text x="${padL + b1 + 5}" y="${y + 15}" font-size="10.5" font-family="monospace" fill="${vPri}" font-weight="700">${cb.mcc.toFixed(3)}</text>
        <rect x="${padL}" y="${y + 21}" width="${b2}" height="11" rx="3" fill="#94a3b8"/><text x="${padL + b2 + 5}" y="${y + 30}" font-size="10.5" font-family="monospace" fill="${vInk2}">${knn.mcc.toFixed(3)}</text>`;
    });
    $("#chartSimStrata").innerHTML = `<svg viewBox="0 0 ${w} ${h}">${body}</svg>`;
  }

  function renderFollowupGrid() {
    const cards = state.lang === "en" ? [
      { tag: "Positive Pilot", cls: "badge-green", title: "Conditions + BCF", metric: "RMSE −24.8% / −34.2%", desc: "Adding exposure concentration and test duration sharply lowers dev and held-out BCF errors." },
      { tag: "Cross-DB Audit", cls: "badge-teal", title: "Canadian CEPA / DSL", metric: "AUROC 0.848–0.857", desc: "Forward transfer holds across n=1,571; reverse transfer to 91 ECHA A1 drops to 0.630." },
      { tag: "Endpoint Split", cls: "badge-amber", title: "Shared P/B/T Multi-Head", metric: "BCF Gain · T Neg-Transfer", desc: "1,901 structures evaluated; only 139 hold complete P, B, and T labels." },
      { tag: "Null Exploration", cls: "badge-slate", title: "Tox21 & MCF7 Omics", metric: "No Stable Gain", desc: "Cross-database pairing sparsity prevented consistent gains over structure-only CatBoost." },
    ] : [
      { tag: "正向先导", cls: "badge-green", title: "实验条件 + BCF", metric: "RMSE −24.8% / −34.2%", desc: "加入暴露浓度与试验时长，开发集与留出集误差显著下降。" },
      { tag: "跨库审计", cls: "badge-teal", title: "加拿大 CEPA/DSL", metric: "AUROC 0.848–0.857", desc: "n=1,571 正向迁移成立；反向 91 例 ECHA 仅 0.630。" },
      { tag: "端点分化", cls: "badge-amber", title: "P/B/T 共享多头", metric: "BCF 略优 · T 负迁移", desc: "1,901 结构对照；三端齐全仅 139 条。" },
      { tag: "阴性探索", cls: "badge-slate", title: "Tox21 & MCF7 转录组", metric: "无稳定跨模态增益", desc: "受跨库配对稀疏限制，未超越纯结构 CatBoost。" },
    ];
    $("#followupGrid").innerHTML = cards.map((f) => `<div class="fup-card"><span class="badge ${f.cls}" style="align-self:flex-start;">${esc(f.tag)}</span><h4>${esc(f.title)}</h4><div class="fup-metric">${esc(f.metric)}</div><p>${esc(f.desc)}</p></div>`).join("");
  }

  function renderResearchCharts() {
    renderBenchmarksChart(); renderSourceMatrixChart(); renderWorkloadChart();
    renderSuChart(); renderDslChart(); renderGlobalShapChart(); renderSimStrataChart(); renderFollowupGrid();
  }

  // ==================== MODALS: 2D SKETCHER (Site-Selectable + Strict Valence Audit) & REST API ====================
  let sketcherRefreshFn = null;
  let sketcherSelectedIdx = -1;
  let sketcherHistory = [];
  let sketcherNotice = null; // { kind: "ok"|"warn"|"err", text: string }

  function pushSketcherHistory(smi) {
    const clean = (smi || "").trim();
    if (!sketcherHistory.length || sketcherHistory[sketcherHistory.length - 1] !== clean) {
      sketcherHistory.push(clean);
      if (sketcherHistory.length > 30) sketcherHistory.shift();
    }
  }

  function renderSketcherPalette() {
    if (!HAS_MOL3D) return;
    const smiEl = $("#sketcherSmiInput");
    $("#sketcherFrags").innerHTML = window.PBTMol3D.FRAGMENTS.map((f, i) => `
      <button class="frag-btn" type="button" data-fidx="${i}"><span>${esc(state.lang === "en" && f.name_en ? f.name_en : f.name)}</span><span class="badge badge-slate">${esc(state.lang === "en" && f.cat_en ? f.cat_en : f.cat)}</span></button>`).join("");
    $$("#sketcherFrags .frag-btn").forEach((b) => b.addEventListener("click", () => {
      pushSketcherHistory(smiEl.value);
      smiEl.value = window.PBTMol3D.FRAGMENTS[Number(b.dataset.fidx)].smi;
      sketcherSelectedIdx = -1;
      sketcherNotice = null;
      if (sketcherRefreshFn) sketcherRefreshFn();
    }));
    $("#sketcherSubs").innerHTML = window.PBTMol3D.SUBSTITUENTS.map((sub, i) => `
      <button class="chip" type="button" data-sidx="${i}">${esc(state.lang === "en" && sub.label_en ? sub.label_en : sub.label)}</button>`).join("");
    $$("#sketcherSubs .chip").forEach((b) => b.addEventListener("click", () => {
      const sub = window.PBTMol3D.SUBSTITUENTS[Number(b.dataset.sidx)];
      const cur = smiEl.value.trim();
      const res = window.PBTBrowserEngine.attachGroupToSmiles(cur, sketcherSelectedIdx, sub.group);
      if (!res.ok) {
        sketcherNotice = { kind: "warn", text: state.lang === "en" ? (res.error_en || res.error) : res.error };
        if (sketcherRefreshFn) sketcherRefreshFn();
        return;
      }
      pushSketcherHistory(cur);
      smiEl.value = res.smiles;
      sketcherSelectedIdx = res.nextSelectedIdx;
      sketcherNotice = res.autoAdvanced
        ? {
            kind: "ok",
            text: t(
              `原位点已饱和，已按化学价态自动连接至 #${res.attachedAt + 1} 位点`,
              `Previous site saturated; attached at valid site #${res.attachedAt + 1}`
            ),
          }
        : {
            kind: "ok",
            text: t(
              `已在 #${res.attachedAt + 1} 位点连接 ${sub.label.replace(/^\+\s*/, "")}（符合化学价态）`,
              `Attached ${sub.label_en.replace(/^\+\s*/, "")} at site #${res.attachedAt + 1} (valence valid)`
            ),
          };
      if (sketcherRefreshFn) sketcherRefreshFn();
    }));
  }

  function initSketcher() {
    if (!HAS_MOL3D) return;
    const smiEl = $("#sketcherSmiInput"), prevEl = $("#sketcherPreview"), barEl = $("#sketcherSiteBar");
    const applyBtn = $("#sketcherApplyBtn");
    sketcherRefreshFn = () => {
      const s = smiEl.value.trim();
      if (!s) {
        sketcherSelectedIdx = -1;
        prevEl.innerHTML = `<span class="muted-text">${t("点击右侧骨架或输入 SMILES 预览 2D 结构", "Pick a scaffold or enter SMILES to preview 2D structure")}</span>`;
        if (barEl) {
          barEl.className = "sketcher-site-bar";
          barEl.textContent = t("请先点击右侧载入基础骨架，再在图上点选碳原子添加取代基", "Pick a scaffold on the right, then click any open atom to attach groups");
        }
        if (applyBtn) applyBtn.disabled = true;
        return;
      }
      try {
        const g = window.PBTBrowserEngine.parseSmilesSingle(s);
        const val = window.PBTBrowserEngine.validateGraphValence(g);
        if (sketcherSelectedIdx < 0 || sketcherSelectedIdx >= g.atoms.length) {
          sketcherSelectedIdx = window.PBTBrowserEngine.pickNextSubstitutableAtom(g, -1);
        }
        prevEl.innerHTML = window.PBTBrowserEngine.renderSmiles2DSvg(g, {
          interactive: true,
          selectedIdx: sketcherSelectedIdx,
        });
        // Bind click selection on every rendered atom hotspot
        prevEl.querySelectorAll(".sk-atom").forEach((node) => {
          node.addEventListener("click", (ev) => {
            ev.stopPropagation();
            sketcherSelectedIdx = Number(node.dataset.aidx);
            sketcherNotice = null;
            sketcherRefreshFn();
          });
        });

        if (barEl) {
          if (!val.ok) {
            barEl.className = "sketcher-site-bar is-err";
            barEl.textContent = t(`化学价态异常：${val.issues[0].msg}`, `Invalid valence: ${val.issues[0].msg_en}`);
          } else if (sketcherNotice) {
            barEl.className = `sketcher-site-bar is-${sketcherNotice.kind}`;
            barEl.textContent = sketcherNotice.text;
          } else if (sketcherSelectedIdx >= 0 && sketcherSelectedIdx < g.atoms.length) {
            const a = g.atoms[sketcherSelectedIdx];
            const fv = window.PBTBrowserEngine.getFreeValence(a);
            const siteName = `${a.aromatic ? t("芳环 ", "Aromatic ") : ""}${a.elem}#${sketcherSelectedIdx + 1}`;
            if (fv > 0) {
              barEl.className = "sketcher-site-bar is-ok";
              barEl.textContent = t(
                `当前位点：${siteName}（剩余可取代位：${fv}）· 点击画布任意绿圈可切换位点`,
                `Selected site: ${siteName} (${fv} open valence) · Click any dashed teal circle to switch`
              );
            } else {
              barEl.className = "sketcher-site-bar is-warn";
              barEl.textContent = t(
                `当前位点：${siteName}（化合价已饱和，不可再加基团；若为环外取代基可点“删去选中”）`,
                `Selected site: ${siteName} (valence saturated; click "Remove Site" if pendant)`
              );
            }
          } else {
            barEl.className = "sketcher-site-bar is-warn";
            barEl.textContent = t("当前分子所有位点化合价均已饱和（可点选环外基团删除或撤销）", "All atoms are valence-saturated (select a pendant group to remove or Undo)");
          }
        }
        if (applyBtn) applyBtn.disabled = !val.ok;
      } catch (e) {
        prevEl.innerHTML = `<span style="color:var(--crimson);font-size:12px;">${esc(e.message)}</span>`;
        if (barEl) {
          barEl.className = "sketcher-site-bar is-err";
          barEl.textContent = t(`SMILES 语法错误：${e.message}`, `SMILES syntax error: ${e.message}`);
        }
        if (applyBtn) applyBtn.disabled = true;
      }
    };
    renderSketcherPalette();
    smiEl.addEventListener("input", () => {
      sketcherSelectedIdx = -1;
      sketcherNotice = null;
      sketcherRefreshFn();
    });
    $("#sketcherUndoBtn").addEventListener("click", () => {
      if (!sketcherHistory.length) {
        sketcherNotice = { kind: "warn", text: t("已是初始状态，无可撤销步骤", "Nothing left to undo") };
        sketcherRefreshFn();
        return;
      }
      smiEl.value = sketcherHistory.pop();
      sketcherSelectedIdx = -1;
      sketcherNotice = { kind: "ok", text: t("已撤销上一步操作", "Reverted last edit") };
      sketcherRefreshFn();
    });
    $("#sketcherDelAtomBtn").addEventListener("click", () => {
      const cur = smiEl.value.trim();
      const res = window.PBTBrowserEngine.removeAtomOrBranch(cur, sketcherSelectedIdx);
      if (!res.ok) {
        sketcherNotice = { kind: "warn", text: state.lang === "en" ? (res.error_en || res.error) : res.error };
        sketcherRefreshFn();
        return;
      }
      pushSketcherHistory(cur);
      smiEl.value = res.smiles;
      sketcherSelectedIdx = res.nextSelectedIdx;
      sketcherNotice = { kind: "ok", text: t("已删除选中的取代基", "Removed selected substituent") };
      sketcherRefreshFn();
    });
    $("#sketcherClearBtn").addEventListener("click", () => {
      if (smiEl.value.trim()) pushSketcherHistory(smiEl.value);
      smiEl.value = "";
      sketcherSelectedIdx = -1;
      sketcherNotice = null;
      sketcherRefreshFn();
    });
    $("#openSketcherBtn").addEventListener("click", () => {
      sketcherHistory = [];
      sketcherSelectedIdx = -1;
      sketcherNotice = null;
      smiEl.value = $("#smilesInput").value.trim() || "c1ccc(-c2ccccc2)cc1";
      sketcherRefreshFn();
      $("#sketcherModal").classList.remove("hidden");
    });
    $("#sketcherApplyBtn").addEventListener("click", () => {
      const s = smiEl.value.trim();
      if (!s) return;
      try {
        const g = window.PBTBrowserEngine.parseSmilesSingle(s);
        const val = window.PBTBrowserEngine.validateGraphValence(g);
        if (!val.ok) {
          sketcherNotice = { kind: "err", text: t(`化学价态异常，无法载入：${val.issues[0].msg}`, `Invalid valence: ${val.issues[0].msg_en}`) };
          sketcherRefreshFn();
          return;
        }
      } catch (e) {
        return;
      }
      $("#sketcherModal").classList.add("hidden");
      $("#smilesInput").value = s;
      renderPresets("");
      runSingleQuery(s);
    });
  }

  function openApiModal() {
    const smi = state.currentSmiles || "CCO";
    $("#apiCurlCode").textContent = state.lang === "en"
      ? `# 1) Frozen 5x5 Ensemble Prediction + 25-Model Native SHAP
curl -s -X POST http://127.0.0.1:8765/api/predict \\
  -H "Content-Type: application/json" \\
  -d '{"smiles": "${smi}"}' | python3 -m json.tool

# 2) RDKit ETKDGv3 + MMFF94 3D Conformer Coordinates
curl -s "http://127.0.0.1:8765/api/conformer3d?smiles=${encodeURIComponent(smi)}"`
      : `# 1) 5×5 冻结深度集成单分子预测 + 25模型原生SHAP
curl -s -X POST http://127.0.0.1:8765/api/predict \\
  -H "Content-Type: application/json" \\
  -d '{"smiles": "${smi}"}' | python3 -m json.tool

# 2) RDKit ETKDGv3 + MMFF94 真实 3D 构象坐标
curl -s "http://127.0.0.1:8765/api/conformer3d?smiles=${encodeURIComponent(smi)}"`;

    $("#apiPyCode").textContent = state.lang === "en"
      ? `import requests

# Submit async 5-stage batch screening job
r = requests.post("http://127.0.0.1:8765/api/jobs", json={
    "lang": "en",
    "records": [
        {"row": 1, "id": "Ethanol", "smiles": "CCO"},
        {"row": 2, "id": "PFHxA", "smiles": "O=C(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"}
    ]
}).json()

# Stream real-time SSE progress events
with requests.get(f"http://127.0.0.1:8765/api/jobs/{r['job_id']}/stream", stream=True) as s:
    for line in s.iter_lines(decode_unicode=True):
        if line.startswith("data: "):
            print(line[6:])`
      : `import requests

# 提交异步 5 阶段批量作业
r = requests.post("http://127.0.0.1:8765/api/jobs", json={
    "lang": "zh",
    "records": [
        {"row": 1, "id": "Ethanol", "smiles": "CCO"},
        {"row": 2, "id": "PFHxA", "smiles": "O=C(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"}
    ]
}).json()

# 读取 SSE 实时进度流
with requests.get(f"http://127.0.0.1:8765/api/jobs/{r['job_id']}/stream", stream=True) as s:
    for line in s.iter_lines(decode_unicode=True):
        if line.startswith("data: "):
            print(line[6:])`;
    $("#apiModal").classList.remove("hidden");
  }

  // ==================== INIT ====================
  function init() {
    let savedTheme = "light";
    try { savedTheme = localStorage.getItem("pbt_studio_theme") || "light"; } catch (_) {}
    applyTheme(savedTheme);

    $$(".nav-tab").forEach((b) => b.addEventListener("click", () => switchTab(b.dataset.tab)));
    $("#themeToggleBtn").addEventListener("click", () => applyTheme(isDark() ? "light" : "dark"));
    $("#langToggleBtn").addEventListener("click", () => { state.lang = state.lang === "zh" ? "en" : "zh"; applyLanguage(); });
    $("#backendStatus").addEventListener("click", () => checkBackend());
    $("#toggleModelCardBtn").addEventListener("click", () => $("#modelCardDrawer").classList.toggle("hidden"));

    $("#openApiBtn").addEventListener("click", openApiModal);
    $$(".modal-close, [data-close]").forEach((b) => b.addEventListener("click", () => $(`#${b.dataset.close}`).classList.add("hidden")));
    $$(".modal-backdrop").forEach((m) => m.addEventListener("click", (e) => { if (e.target === m) m.classList.add("hidden"); }));
    $$(".copy-code-btn").forEach((b) => b.addEventListener("click", () => {
      navigator.clipboard?.writeText($(`#${b.dataset.target}`).textContent).catch(() => {});
      b.textContent = t("已复制", "Copied"); setTimeout(() => { b.textContent = t("复制", "Copy"); }, 1200);
    }));

    $("#predictBtn").addEventListener("click", () => { renderPresets(""); runSingleQuery($("#smilesInput").value); });
    $("#clearBtn").addEventListener("click", () => { destroyActive3D(); state.lastViewCtx = null; $("#smilesInput").value = ""; $("#singleResultRoot").innerHTML = ""; setSingleNotice(""); renderPresets(""); });
    $("#smilesInput").addEventListener("keydown", (e) => { if (e.key === "Enter") { e.preventDefault(); renderPresets(""); runSingleQuery($("#smilesInput").value); } });

    $("#batchTemplateBtn").addEventListener("click", downloadTemplateExcel);
    const dz = $("#excelDropzone");
    $("#excelFileInput").addEventListener("change", (e) => handleBatchFile(e.target.files?.[0]));
    dz.addEventListener("dragover", (e) => { e.preventDefault(); dz.classList.add("dragover"); });
    dz.addEventListener("dragleave", () => dz.classList.remove("dragover"));
    dz.addEventListener("drop", (e) => { e.preventDefault(); dz.classList.remove("dragover"); if (e.dataTransfer.files?.[0]) handleBatchFile(e.dataTransfer.files[0]); });
    $("#batchSampleBtn").addEventListener("click", () => {
      const sampleIds = [69, 1173, 585, 402, 223, 941, 426, 579, 8, 9];
      const records = sampleIds.map((id, i) => ({ row: i + 1, id: `S127-${id}`, smiles: s127ById.get(id).smi }));
      records.push({ row: 11, id: "Ethanol", smiles: "CCO" });
      records.push({ row: 12, id: "PFHxA", smiles: "O=C(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" });
      const preview = records.slice(0, 8).map((r) => ({ ID: r.id, SMILES: r.smiles }));
      renderBatchInputPreview({ headers: ["ID", "SMILES"], smiles_col: "SMILES", count: records.length, preview, records }, t("12条混合测试示例.xlsx", "12_mixed_samples.xlsx"));
    });
    $("#runBatchBtn").addEventListener("click", executeBatchPipeline);
    $("#downloadXlsxBtn").addEventListener("click", () => state.serverConnected ? downloadServerFile("/api/export_xlsx", "PBT_screening_results.xlsx") : downloadCsv("PBT_screening_results.csv", state.batchValid));
    $("#downloadSdfBtn").addEventListener("click", () => downloadServerFile("/api/export_sdf", "PBT_screening_results.sdf"));
    $("#downloadCsvBtn").addEventListener("click", () => downloadCsv("PBT_screening_results.csv", state.batchValid));
    $("#sendToParetoBtn").addEventListener("click", () => {
      state.spaceDataset = "batch";
      $$("#spaceDatasetToggle .seg-btn").forEach((b) => b.classList.toggle("active", b.dataset.ds === "batch"));
      state.minGate = 0; state.minAd = 0; state.ringFOnly = false; state.flagFreeOnly = false; state.selectedScaffold = null;
      $("#sliderMinGate").value = 0; $("#valMinGate").textContent = "0.00";
      $("#sliderMinAd").value = 0; $("#valMinAd").textContent = "0.00";
      $("#chkRingFOnly").checked = false; $("#chkFlagFree").checked = false;
      switchTab("space");
    });

    $$("#spaceDatasetToggle .seg-btn").forEach((b) => b.addEventListener("click", () => {
      $$("#spaceDatasetToggle .seg-btn").forEach((x) => x.classList.toggle("active", x === b));
      state.spaceDataset = b.dataset.ds; state.selectedScaffold = null; state.s127Page = 1;
      renderSpaceAll();
    }));
    $("#sliderMinGate").addEventListener("input", (e) => { state.minGate = Number(e.target.value); $("#valMinGate").textContent = state.minGate.toFixed(2); state.s127Page = 1; renderSpaceAll(); });
    $("#sliderMinAd").addEventListener("input", (e) => { state.minAd = Number(e.target.value); $("#valMinAd").textContent = state.minAd.toFixed(2); state.s127Page = 1; renderSpaceAll(); });
    $("#chkRingFOnly").addEventListener("change", (e) => { state.ringFOnly = e.target.checked; state.s127Page = 1; renderSpaceAll(); });
    $("#chkFlagFree").addEventListener("change", (e) => { state.flagFreeOnly = e.target.checked; state.s127Page = 1; renderSpaceAll(); });
    $("#chkPareto").addEventListener("change", (e) => { state.showPareto = e.target.checked; drawSpaceScatter(); });
    $("#clearScaffoldBtn").addEventListener("click", () => { state.selectedScaffold = null; renderSpaceAll(); });
    $("#resetSpaceFiltersBtn").addEventListener("click", () => {
      state.minGate = 0; state.minAd = 0; state.ringFOnly = false; state.flagFreeOnly = false; state.selectedScaffold = null; state.s127Search = "";
      $("#sliderMinGate").value = 0; $("#valMinGate").textContent = "0.00";
      $("#sliderMinAd").value = 0; $("#valMinAd").textContent = "0.00";
      $("#chkRingFOnly").checked = false; $("#chkFlagFree").checked = false; $("#s127Search").value = "";
      renderSpaceAll();
    });
    $$("#scatterColorMode .seg-btn").forEach((b) => b.addEventListener("click", () => {
      $$("#scatterColorMode .seg-btn").forEach((x) => x.classList.toggle("active", x === b));
      state.scatterMode = b.dataset.mode; drawSpaceScatter();
    }));
    $("#s127Search").addEventListener("input", (e) => { state.s127Search = e.target.value; state.s127Page = 1; renderSpaceAll(); });
    $("#s127Sort").addEventListener("change", (e) => { state.s127Sort = e.target.value; state.s127Page = 1; renderSpaceTable(); });
    $("#prevPageBtn").addEventListener("click", () => { if (state.s127Page > 1) { state.s127Page--; renderSpaceTable(); } });
    $("#nextPageBtn").addEventListener("click", () => { state.s127Page++; renderSpaceTable(); });
    $("#exportFilteredBtn").addEventListener("click", () => downloadCsv("PBT_ChemicalSpace_Filtered.csv", getFilteredSpaceRows().map((r) => ({
      ID: r.isBatch ? r.id : `S127-${r.id}`, Abbreviation: r.abbr || "", CAS: r.cas || "", SMILES: r.smi,
      Gate_Probability: r.gate, Threshold_Distance: r.tdist, AD_Status: r.ad, Nearest_Dev_Sim: r.sim,
      Review_Tier: r.tier, Is_Ring_F: r.rf, Ring_F_Both03: r.rf ? !!r.rf_cov?.both03 : "",
    }))));

    $$("#benchMetricToggle .seg-btn").forEach((b) => b.addEventListener("click", () => {
      $$("#benchMetricToggle .seg-btn").forEach((x) => x.classList.toggle("active", x === b));
      state.benchMetric = b.dataset.metric; renderBenchmarksChart();
    }));

    bindScatterEvents();
    initSketcher();
    window.addEventListener("resize", () => { if ($("#tab-space").classList.contains("active")) drawSpaceScatter(); });

    // Initial landing: S127-69 Ring-F Biphenyl LCM in 3D/2D Studio Viewport!
    renderPresets("s69");
    renderCases8();
    renderResearchKpis();
    const s69 = s127ById.get(69);
    $("#smilesInput").value = s69.smi;
    showS127Result(s69);
    checkBackend();
  }

  init();
})();
