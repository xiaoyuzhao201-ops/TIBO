/** Shared rendering and static-file utilities. External data are always escaped. */
export const repo = "https://github.com/xiaoyuzhao201-ops/TIBO";
export const paper = repo + "/tree/main/study/g23";
export const commons = "https://commons.wikimedia.org/wiki/File:Zostera_marina_nf_clean.jpg";
export const $ = (s, within = document) => within.querySelector(s);
export const $$ = (s, within = document) => [...within.querySelectorAll(s)];
export const h = value => String(value ?? "").replace(/[&<>"']/g, k => (
  {"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[k]));
export const unique = seq => [...new Set(seq.filter(Boolean))];
export const fold = v => String(v ?? "").normalize("NFKD").toLowerCase().replace(/\p{M}/gu, "")
  .replaceAll("_", " ").replace(/\s+/g, " ").trim();
export const count = n => (n ?? 0).toLocaleString("en-US");
export const pct = (n, places=1) => n == null ? "—" : (100*n).toFixed(places) + "%";
export const dec = (n, places=2) => n == null ? "—" : Number(Number(n).toFixed(places)).toString();
export function stateText(value) {
  if (!value || value.type==="unknown") return t("未知","Unknown");
  if (value.type==="candidates") return value.values.join(" / ");
  if (value.type==="distribution") return Object.entries(value.weights).map(([k,v])=>k+" "+pct(v)).join(" · ");
  const label={
    reported_absent:t("原文报为缺失","Reported absent"),
    marine:t("海生","Marine"),fresh:t("淡水","Fresh water"),floating:t("漂浮","Floating"),
    submerged:t("沉水","Submerged"),detected:t("检出","Detected"),
    undetected:t("未检出","Not detected"),partial:t("部分","Partial"),
    long:t("长型","Long"),short:t("短型","Short")
  }[value.value];
  return String(label ?? value.value ?? t("未知","Unknown"));
}
export const clamp = (x, low, high) => Math.min(high, Math.max(low, x));
export const keyed = rows => new Map(rows.map(r => [r.id, r]));
export const addTo = (map, key, v) => {
  if (!map.has(key)) map.set(key, []);
  map.get(key).push(v);
};
export let lang = "zh";
export function setLang(val) {
  lang = val === "en" ? "en" : "zh";
  document.documentElement.lang = lang === "en" ? "en" : "zh-Hans";
}
export const t = (zh, en) => lang === "en" ? en : zh;
export const tx = (obj) => obj?.[lang] ?? obj?.zh ?? obj ?? "";
export const s = (name, size=18, cls="") => `<svg class="icon ${cls}" width="${size}" height="${size}" aria-hidden="true"><use href="#i-${name}"/></svg>`;
export function iconButton(action, name, title, options="") {
  return `<button class="icon-btn" type="button" data-act="${action}" aria-label="${h(title)}" title="${h(title)}" ${options}>${s(name)}</button>`;
}
export const textLink = (url, title, css = "") => /^https?:\/\//.test(url)
  ? `<a class="${css}" href="${h(url)}" target="_blank" rel="noopener noreferrer">${h(title)}${s("out",14)}</a>`
  : `<span>${h(title)}</span>`;

const cache = new Map();
export function file(name, tsv=false) {
  if (!cache.has(name)) cache.set(name, (async () => {
    const path = `data/${name}.${tsv ? "tsv" : "json.gz"}`;
    const response = await fetch(path);
    if (!response.ok) throw new Error(path + " · HTTP " + response.status);
    if (tsv) return (await response.text()).trimEnd().split(/\r?\n/).slice(1).filter(Boolean)
      .map(line => line.split("\t"));
    const bytes = new Uint8Array(await response.arrayBuffer());
    // Some static servers apply Content-Encoding themselves.
    if (bytes[0] === 31 && bytes[1] === 139) {
      if (!globalThis.DecompressionStream)
        throw new Error(t("请使用支持 gzip 解压的现代浏览器。", "A browser with gzip decompression is required."));
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
      return new Response(stream).json();
    }
    return JSON.parse(new TextDecoder().decode(bytes));
  })().catch(error => {cache.delete(name); throw error;}));
  return cache.get(name);
}

export function link(page, params={}) {
  const q = new URLSearchParams();
  if (lang === "en") q.set("lang", "en");
  for (const [k, v] of Object.entries(params)) {
    if (v != null && v !== "" && v !== false) q.set(k, String(v));
  }
  return "#" + page + (q.size ? "?" + q.toString() : "");
}
export function route() {
  const [page, query] = location.hash.slice(1).split("?");
  const p = Object.fromEntries(new URLSearchParams(query));
  return {page: ["tree","review","cases","events","research","about"].includes(page) ? page : "tree", p};
}
export const treeLink = (view, id, extra={}) => link("tree", {view, id, ...extra});
export const reviewLink = (id, branch, policy) => link("review",{id,branch,policy});
export const caseLink = (id, test) => link("cases", {id, test});
export const eventLink = (id) => link("events", {id});
export function unavailable(page, id, params = {}) {
  document.title=t("未找到记录","Record not found")+" · TIBO";
  $("#main").innerHTML=`<section class="simple-dialog shell" id="missing-record">
    <h1>${t("未找到记录","Record not found")}</h1>
    <p role="alert">${t("本版没有匹配当前链接的记录。请核对编号或版本。","No matching record in this edition. Check the ID and version.")}</p>
    <p><code>${h(id)}</code></p>
    <a class="btn" href="${h(link(page,params))}">${t("返回浏览","Browse records")}</a>
  </section>`;
}
export function filterNotice(parent) {
  parent.insertAdjacentHTML("afterbegin",`<p class="notice route-notice" role="status">${t(
    "当前编号不在链接指定的筛选范围内。已保留原编号并取消筛选。","This ID fell outside the link’s filters. Filters have been cleared to show the requested record.")}</p>`);
}
export function replaceRoute(page, params) {
  history.replaceState(null, "", link(page, params));
}
let toaster;
export function toast(text) {
  const n = $("#toast");
  n.textContent = text;
  n.hidden = false;
  clearTimeout(toaster);
  toaster = setTimeout(() => n.hidden = true, 3200);
}
export async function copyLink(url = location.href) {
  try {
    await navigator.clipboard.writeText(url);
    toast(t("已复制当前链接", "Link copied"));
  } catch {
    const dialog = $("#share");
    $("input", dialog).value = url;
    $("h2", dialog).textContent = t("复制链接", "Copy link");
    dialog.showModal();
    $("input", dialog).select();
  }
}
export function download(name, mime, str) {
  const url = URL.createObjectURL(new Blob([str], {type: mime}));
  const a = Object.assign(document.createElement("a"), {href:url, download:name});
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
}
export function bindClicks(parent, fn, signal) {
  parent.addEventListener("click", e => {
    const el = e.target.closest("[data-act]");
    if (el && parent.contains(el)) fn(el.dataset.act, el, e);
  }, {signal});
}
export function claimLabel(level) {
  return {A:t("可定位遗传差分", "Mapped genetic change"),
    B:t("有遗传依据，仍有缺口", "Partial genetic account"),
    C:t("遗传解释待查", "Genetic basis open")}[level] || level;
}
export const studyName = k => ({kew4:"Kew 4.0", nuclear:"Zuntini 2024", chen:"Chen 2022",
  onekp:"OneKP 2019", figure:"OneKP · Fig. S8", li23:"Li 2023",dates:"Zuntini 2024"}[k] ?? k);
export const verdictText = k => ({
  supports: t("双方支持候选", "Both support candidate"), counter: t("存在反证", "Counterevidence"),
  open: t("未分清", "Open"), unresolved: t("未分清", "Open"), insufficient: t("观测不足", "Insufficient"),
  not_tested: t("未测", "Untested"), xz:t("候选方向", "Candidate"), xy:t("发表方向", "Published"),
  yz:t("第三方向", "Third"), mixed:t("无稳健多数", "No robust majority"), missing:t("资料不足", "Missing"),
  single:t("仅一个位点","One locus only")
}[k] || k);
