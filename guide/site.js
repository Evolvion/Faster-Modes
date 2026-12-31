"use strict";
(() => {
  const all = (q, root = document) => Array.from(root.querySelectorAll(q));
  const get = id => document.getElementById(id);
  const jump = get("jump");
  if (jump) {
    jump.addEventListener("change", () => {
      if (jump.value) {
        location.hash = jump.value;
        get(jump.value)?.scrollIntoView();
        jump.value = "";
      }
    });
    const notes = get("notes");
    const list = all(".note");
    const refresh = () => {
      const open = list.every(d => d.open);
      notes.textContent = open ? "Close all notes" : "Show all notes";
      notes.setAttribute("aria-pressed", String(open));
    };
    notes.addEventListener("click", () => {
      const open = !list.every(d => d.open);
      const old = document.elementFromPoint(innerWidth / 2, innerHeight / 2)?.closest("p,h2,h3,.display");
      const y = old?.getBoundingClientRect().top;
      list.forEach(d => { d.open = open; });
      if (old) scrollBy(0,old.getBoundingClientRect().top - y);
      refresh();
    });
    list.forEach(d => d.addEventListener("toggle", refresh));
    const links = all(".contents nav a");
    let scheduled = false;
    function observe() {
      scheduled = false;
      const current = links.filter(a => get(a.hash.slice(1)).getBoundingClientRect().top < 168).at(-1) || links[0];
      links.forEach(a => a === current ? a.setAttribute("aria-current","location") : a.removeAttribute("aria-current"));
    }
    addEventListener("scroll", () => {
      if (!scheduled) requestAnimationFrame(observe);
      scheduled = true;
    }, {passive:true});
    observe();
  }
  const search = get("search");
  if (search) {
    const groups = all(".module"), cards = all(".declaration"), chooser = get("module");
    const expand = get("expand");
    const corpus = new Map(cards.map(d => [d,d.textContent.toLowerCase().replaceAll("_"," ")]));
    function visible() { return cards.filter(d => !d.hidden); }
    function updateToggle() {
      const shown = visible();
      const open = shown.length && shown.every(d => d.open);
      expand.disabled = !shown.length;
      expand.textContent = open ? "Collapse all" : "Expand all";
      expand.setAttribute("aria-pressed", String(Boolean(open)));
    }
    function filter() {
      const words = search.value.toLowerCase().replaceAll("_"," ").trim().split(/\s+/);
      for (const section of groups) {
        const matchModule = !chooser.value || chooser.value === section.dataset.name;
        const items = all(".declaration",section);
        for (const card of items) {
          const content = corpus.get(card) + " " + section.querySelector("h2").textContent.toLowerCase();
          card.hidden = !matchModule || !words.every(w => content.includes(w));
        }
        section.hidden = items.every(d => d.hidden);
      }
      get("empty").hidden = visible().length > 0;
      get("results").textContent = visible().length + " of " + cards.length + " declarations";
      updateToggle();
    }
    chooser.addEventListener("change", filter);
    search.addEventListener("input", filter);
    expand.addEventListener("click", () => {
      const shown = visible(), open = !shown.every(d => d.open);
      shown.forEach(d => {d.open = open;});
      updateToggle();
    });
    cards.forEach(d => d.addEventListener("toggle", updateToggle));
    function reveal() {
      const item = get(decodeURIComponent(location.hash.slice(1)));
      if (!item) return;
      if (item.hidden) { search.value = ""; chooser.value = ""; filter(); }
      if (item.matches(".declaration")) item.open = true;
      requestAnimationFrame(() => item.scrollIntoView({block:"start"}));
    }
    all(".copy").forEach(button => button.addEventListener("click", async () => {
      const code = button.closest("details").querySelector("pre code");
      try {
        await navigator.clipboard.writeText(code.textContent);
        button.textContent = "Copied";
      } catch {
        const span = document.createRange();
        span.selectNodeContents(code);
        const selection = getSelection();
        selection.removeAllRanges();
        selection.addRange(span);
        button.textContent = "Selected · copy manually";
      }
      setTimeout(() => {button.textContent = "Copy code";}, 2400);
    }));
    filter();
    reveal();
    addEventListener("hashchange", reveal);
  }
})();

/* Evolvion guide interface */
;(() => {
  if (typeof document === 'undefined' || !document.currentScript || document.getElementById('evg-assets')) return
  const css = document.createElement('link'), js = document.createElement('script')
  css.id = 'evg-assets'
  css.rel = 'stylesheet'
  css.href = 'guide/evolvion.css?v=d1b161f9fb53'
  js.src = 'guide/evolvion.js?v=d1b161f9fb53'
  document.head.append(css, js)
})()
/* End Evolvion guide interface */
