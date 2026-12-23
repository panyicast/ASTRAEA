import { getLang, pick, t } from "./i18n.js?v=11";

const eras = [
  [1959, "LUNA_1", "叩问月宫", "First Encounters"],
  [1969, "APOLLO_11", "人类的足迹", "Human Footprints"],
  [1977, "VOYAGER_1", "远航巨行星", "The Giant Planets"],
  [1990, "HITEN", "新的边疆", "New Frontiers"],
  [2004, "MESSENGER", "群星竞渡", "Across the Solar System"],
  [2020, "07_CE5", "重返月球", "Return to the Moon"],
];
const byId = (id) => document.getElementById(id);
const title = (m) => pick(m, "name_cn", "name_en").replace(/\s*[（(].*$/, "").trim();
const illustration = "./assets/exhibition/descent.webp";

// Group by primary destination, keeping launch ties in catalog order.
const lunar = new Set(["china_lunar", "apollo_lunar", "us_lunar", "ussr_lunar", "intl_lunar", "artemis_cislunar"]);
const targets = [
  ["all", "全部", "All"],
  ["moon", "月球", "Moon"],
  ["mars", "火星", "Mars"],
  ["venus", "金星", "Venus"],
  ["mercury", "水星", "Mercury"],
  ["outer", "外行星与星际", "Outer planets & beyond"],
  ["small_body", "小天体", "Small bodies"],
  ["solar_helio", "太阳与深空天文台", "Sun & observatories"],
];
const destination = m => lunar.has(m.category) ? "moon" : m.category;
const yearOf = m => Number(m.launch_utc.slice(0, 4));
const element = (tag, text) => {
  const node = document.createElement(tag);
  node.textContent = text;
  return node;
};

export function createChronicle(catalog, images, navigate, params) {
  const all = [...catalog].sort((a, b) => Date.parse(a.launch_utc) - Date.parse(b.launch_utc));
  const groups = new Map(targets.map(([key]) => [key, key === "all" ? all : all.filter(m => destination(m) === key)]));
  let target = groups.get(params.get("target"))?.length ? params.get("target") : "all";
  let entries = groups.get(target);
  let listMode = params.get("layout") === "list" || (!params.has("layout") && target !== "all");
  const initialMission = target === "all" ? all.find(m => m.mission_id === "APOLLO_11") || all[0] : entries[0];
  const view = byId("view-chronicle");
  const tabs = byId("target-tabs");
  const select = byId("target-select");
  const mode = byId("timeline-mode");
  const timeline = byId("target-timeline");
  const scroller = byId("timeline-scroll");
  const events = byId("timeline-events");
  const years = byId("target-year");
  const rail = byId("era-rail");
  let index = 0;

  function setTarget(key) {
    target = key;
    entries = groups.get(key);
  }
  function choose(key) {
    if (key === target) return;
    const current = entries[index];
    setTarget(key);
    // Open a standalone timeline when choosing a destination from the overview.
    if (target !== "all") listMode = true;
    navigate("chronicle", (entries.includes(current) ? current : entries[0]).mission_id);
    scroller.scrollTop = 0;
  }
  function alignSelection(id) {
    // A global search can explicitly choose a mission outside this timeline.
    if (target !== "all" && !entries.some(m => m.mission_id === id)) setTarget("all");
  }
  function writeParams(query) {
    if (target === "all") query.delete("target");
    else query.set("target", target);
    if (listMode || target !== "all") query.set("layout", listMode ? "list" : "story");
    else query.delete("layout");
  }
  for (const [key] of targets) {
    const button = document.createElement("button");
    button.value = key;
    button.disabled = !groups.get(key).length;
    button.onclick = () => choose(key);
    tabs.append(button);
    select.add(new Option("", key));
    select.lastChild.disabled = button.disabled;
  }
  select.onchange = () => choose(select.value);
  mode.onclick = () => {
    listMode = !listMode;
    navigate("chronicle", entries[index].mission_id);
    if (listMode) reveal(index);
  };

  function reveal(i) {
    const row = events.children[i];
    if (!row) return;
    scroller.scrollTop = row.offsetTop;
  }
  years.onchange = () => {
    const row = Number(years.value);
    navigate("chronicle", entries[row].mission_id);
    reveal(row);
  };
  function renderList(english, label) {
    byId("target-title").textContent = label + (english ? " missions" : "任务时间线");
    byId("target-range").textContent = yearOf(entries[0]) + " — " + yearOf(entries.at(-1)) +
      "   /   " + entries.length + (english ? " missions" : " 项任务");
    const cacheKey = target + "-" + getLang();
    if (events.dataset.group === cacheKey) {
      events.querySelector("[aria-current]")?.removeAttribute("aria-current");
      events.children[index].setAttribute("aria-current", "true");
      return;
    }
    const previousId = Array.from(events.children).find(row => row.offsetTop + row.offsetHeight > scroller.scrollTop)?.dataset.mission;
    events.dataset.group = cacheKey;
    const jump = english ? "Jump to year" : "跳转年份";
    years.setAttribute("aria-label", jump);
    years.replaceChildren(new Option(jump, ""));
    const rows = entries.map((m, i) => {
      const year = yearOf(m);
      const first = !i || yearOf(entries[i - 1]) !== year;
      if (first) years.add(new Option(year, i));
      const row = document.createElement("li");
      row.dataset.mission = m.mission_id;
      if (first) row.className = "year-start";
      if (i === index) row.setAttribute("aria-current", "true");
      const date = document.createElement("time");
      date.dateTime = m.launch_utc;
      date.title = m.launch_utc;
      date.append(element("b", year), element("span", m.launch_utc.slice(5, 10).replace("-", ".")));
      const name = element("button", pick(m, "name_cn", "name_en"));
      name.className = "event-name";
      name.onclick = () => {
        listMode = false;
        navigate("chronicle", m.mission_id);
        mode.focus({ preventScroll: true });
      };
      row.append(date, name, element("small", m.agency || ""));
      for (const [page, key] of [["3d", "replay"], ["dossier", "tab_dossier"]]) {
        const action = element("button", t(key));
        action.setAttribute("aria-label", t(key) + " · " + name.textContent);
        action.onclick = () => navigate(page, m.mission_id);
        row.append(action);
      }
      return row;
    });
    events.replaceChildren(...rows);
    if (previousId) {
      const i = entries.findIndex(m => m.mission_id === previousId);
      if (i !== -1) reveal(i);
    } else if (params.has("mission")) {
      reveal(index);
    }
  }

  function renderBar(english) {
    const prompt = english ? "Mission destination" : "探测目标";
    select.setAttribute("aria-label", prompt);
    tabs.setAttribute("aria-label", prompt);
    let label;
    targets.forEach(([key, cn, en], i) => {
      const name = english ? en : cn;
      const count = groups.get(key).length;
      const button = tabs.children[i];
      button.replaceChildren(name, element("small", count));
      button.setAttribute("aria-pressed", String(target === key));
      select.options[i].textContent = name + "  ·  " + count;
      if (target === key) label = name;
    });
    select.value = target;
    mode.textContent = listMode ? (english ? "Story view" : "影像浏览") : (english ? "Timeline" : "时间列表");
    mode.setAttribute("aria-expanded", String(listMode));
    timeline.hidden = !listMode;
    view.classList.toggle("list-mode", listMode);
    if (listMode) renderList(english, label);
    return label;
  }

  const chapters = eras.map(([year, id, cn, en]) => {
    const button = document.createElement("button");
    button.textContent = year;
    button.addEventListener("click", () => {
      const anchor = entries.find(m => m.mission_id === id) || entries.find(m => yearOf(m) >= year);
      if (anchor) {
        navigate("chronicle", anchor.mission_id);
        if (listMode) reveal(index);
      }
    });
    rail.append(button);
    return { year, cn, en, button };
  });

  function advance(step, page = "chronicle") {
    const next = entries[index + step];
    if (!next) return;
    navigate(page, next.mission_id);
    if (listMode && page === "chronicle") reveal(index);
  }
  byId("story-prev").onclick = () => advance(-1);
  byId("story-next").onclick = () => advance(1);
  const frames = byId("frames");
  let start;
  frames.addEventListener("touchstart", e => { start = e.touches[0].clientX; }, { passive: true });
  frames.addEventListener("touchend", e => {
    const dx = e.changedTouches[0].clientX - start;
    if (Math.abs(dx) > 45) advance(dx < 0 ? 1 : -1);
  });

  function render(id, visible) {
    const english = getLang() === "en";
    index = Math.max(0, entries.findIndex(m => m.mission_id === id));
    const current = entries[index];
    if (!current) return;
    const era = Math.max(0, chapters.findLastIndex(c => c.year <= yearOf(current)));
    const reset = byId("clear-target");
    reset.hidden = target === "all";
    if (!reset.hidden) {
      const name = targets.find(item => item[0] === target)[english ? 2 : 1];
      reset.textContent = name + (english ? "  ·  All destinations ↗" : "  ·  查看全部目标 ↗");
      reset.onclick = () => choose("all");
    }
    chapters.forEach(({ button, cn, en }, i) => {
      const end = chapters[i + 1]?.year ?? Infinity;
      button.disabled = !entries.some(m => yearOf(m) >= chapters[i].year && yearOf(m) < end);
      button.title = english ? en : cn;
      button.setAttribute("aria-label", button.textContent + " · " + button.title);
      button.classList.toggle("selected", i === era);
    });
    if (!visible) return;
    const label = renderBar(english);
    if (listMode) return;
    const { cn, en, year } = chapters[era];
    const end = era + 1 < chapters.length ? chapters[era + 1].year - 1 : yearOf(all.at(-1));
    const numeral = english ? "CHAPTER 0" + (era + 1) : "第" + "一二三四五六"[era] + "章";
    byId("era-name").textContent = numeral + "  /  " + year + " — " + end;
    byId("era-title").textContent = target === "all" ? (english ? en : cn) : label;
    if (target !== "all") {
      byId("era-name").textContent = yearOf(entries[0]) + " — " + yearOf(entries.at(-1)) + "  /  " + (index + 1) + " / " + entries.length;
    }
    byId("story-name").textContent = current.launch_utc.slice(0, 10).replaceAll("-", ".") + "   |   " + title(current);
    const apollo = id === "APOLLO_11";
    byId("story-description").textContent = apollo
      ? (english ? "Three astronauts departed Kennedy Space Center for the Moon." : "从肯尼迪航天中心启程，三名宇航员飞向月球。")
      : [current.agency, english ? current.orbit_type_en || t("filter_" + current.category) : current.orbit_type_cn].filter(Boolean).join("  ·  ");
    const info = images[id];
    const chapter = byId("chapter");
    const url = apollo ? illustration : info ? "./assets/spacecraft/" + info.file : "./assets/textures/starfield_j2000.jpg";
    chapter.style.backgroundImage = "url(" + JSON.stringify(url) + ")";
    chapter.classList.toggle("descent", apollo);
    byId("art-credit").textContent = apollo ? (english ? "AI illustration" : "AI 场景插画")
      : info?.credit || (english ? "J2000 star field" : "J2000 星空背景");
    byId("story-prev").disabled = index === 0;
    byId("story-next").disabled = index === entries.length - 1;
    const count = window.matchMedia("(max-width: 700px)").matches ? 3 : 5;
    const first = Math.max(0, Math.min(index - Math.floor(count / 2), entries.length - count));
    frames.replaceChildren(...entries.slice(first, first + count).map(m => {
      const button = document.createElement("button");
      button.className = "film-frame";
      button.title = pick(m, "name_cn", "name_en");
      button.setAttribute("aria-pressed", String(m === current));
      const still = document.createElement("span");
      still.className = "still";
      const asset = images[m.mission_id];
      if (asset) {
        const image = new Image();
        image.src = "./assets/spacecraft/" + asset.file;
        image.alt = "";
        still.append(image);
        still.title = asset.credit;
      } else {
        still.textContent = m.mission_id.replaceAll("_", " ");
      }
      const date = document.createElement("time");
      date.dateTime = m.launch_utc;
      date.textContent = m.launch_utc.slice(0, 7).replace("-", ".");
      const label = document.createElement("span");
      label.textContent = title(m);
      button.append(still, date, label);
      button.onclick = () => {
        navigate("chronicle", m.mission_id);
        frames.querySelector('[aria-pressed="true"]')?.focus({ preventScroll: true });
      };
      return button;
    }));
  }
  return { render, advance, initialMission, alignSelection, writeParams, get filtered() { return target !== "all"; } };
}

export function bindDossierSections(el, onChange) {
  const bar = el.querySelector(".record-nav");
  const panels = el.querySelectorAll("[data-section]");
  const english = getLang() === "en";
  const groups = [
    ["overview", "任务概览", "Overview"],
    ["flight", "轨道机动", "Maneuvers"],
    ["validation", "精度验证", "Validation"],
    ["references", "参考文献", "References"],
  ];
  function activate(key) {
    for (const panel of panels) panel.hidden = panel.dataset.section !== key;
    for (const button of bar.children) button.setAttribute("aria-pressed", String(button.value === key));
  }
  for (const [key, zh, en] of groups) {
    const button = document.createElement("button");
    button.value = key;
    button.textContent = english ? en : zh;
    button.onclick = () => {
      activate(key);
      onChange();
    };
    bar.append(button);
  }
  activate("overview");
}
