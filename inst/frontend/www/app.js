(function () {
  function showPage(page) {
    document.querySelectorAll(".cpop-page").forEach(function (el) {
      el.classList.toggle("show", el.getAttribute("data-page") === page);
    });
    document.querySelectorAll(".cpop-navlink").forEach(function (el) {
      el.classList.toggle("on", el.getAttribute("data-page") === page);
    });
  }

  function truncateSelectize() {
    /* Species uses a real multi-select; do not collapse items to "+N more". */
  }

  function syncFigCards() {
    document.querySelectorAll(".cpop-fig").forEach(function (fig) {
      var inp = fig.querySelector(".ck input[type='checkbox']");
      if (!inp) return;
      fig.classList.toggle("on", !!inp.checked);
    });
  }

  function canvasState(el) {
    if (!el._cpop) {
      el._cpop = {
        scale: 1, x: 0, y: 0, fit: 1, mw: 0, mh: 0, user: false,
        drag: false, sx: 0, sy: 0, ox: 0, oy: 0
      };
    }
    return el._cpop;
  }

  function canvasMedia(el) {
    return el.querySelector(".cpop-canvas-media, img, object, svg");
  }

  function mediaSize(media) {
    if (!media) return { w: 0, h: 0 };
    if (media.tagName === "IMG") {
      return { w: media.naturalWidth || media.width || 0, h: media.naturalHeight || media.height || 0 };
    }
    if (media.tagName === "OBJECT" || media.tagName === "SVG" || media.tagName === "EMBED") {
      try {
        var doc = media.contentDocument;
        var svg = doc && doc.querySelector ? doc.querySelector("svg") : (media.tagName === "SVG" ? media : null);
        if (svg) {
          var vb = svg.viewBox && svg.viewBox.baseVal;
          if (vb && vb.width && vb.height) return { w: vb.width, h: vb.height };
          if (svg.width && svg.height) {
            var sw = parseFloat(svg.width.baseVal ? svg.width.baseVal.value : svg.getAttribute("width"));
            var sh = parseFloat(svg.height.baseVal ? svg.height.baseVal.value : svg.getAttribute("height"));
            if (sw && sh) return { w: sw, h: sh };
          }
        }
      } catch (err) {}
    }
    var r = media.getBoundingClientRect();
    return { w: r.width || 0, h: r.height || 0 };
  }

  function whenMediaReady(media, cb) {
    if (!media) return;
    if (media.tagName === "IMG") {
      if (media.complete && media.naturalWidth) {
        cb();
        return;
      }
      media.addEventListener("load", cb, { once: true });
      return;
    }
    media.addEventListener("load", cb, { once: true });
    setTimeout(cb, 250);
  }

  function applyCanvas(el) {
    var s = canvasState(el);
    var media = canvasMedia(el);
    if (!media) return;
    if (s.mw && s.mh) {
      media.style.width = s.mw + "px";
      media.style.height = s.mh + "px";
      media.style.maxWidth = "none";
      media.style.maxHeight = "none";
    }
    media.style.transformOrigin = "0 0";
    media.style.transform = "translate(" + s.x + "px," + s.y + "px) scale(" + s.scale + ")";
  }

  /* Height the user gave the canvas by dragging its resize handle (kept across
     figures); null while the canvas follows the viewport. */
  var userCanvasH = null;

  /* Viewport height left below the top of the canvas, with a small margin. */
  function availableCanvasHeight(wrap) {
    var top = wrap.getBoundingClientRect().top;
    top = Math.min(Math.max(top, 56), window.innerHeight * 0.45);
    return Math.max(260, Math.floor(window.innerHeight - top - 96));
  }

  function layoutCanvas(el, resetUser) {
    var wrap = el.closest(".cpop-canvas-wrap") || el;
    var media = canvasMedia(el);
    if (!media) return;
    var sz = mediaSize(media);
    if (!sz.w || !sz.h) return;
    var s = canvasState(el);
    s.mw = sz.w;
    s.mh = sz.h;
    var maxW = wrap.clientWidth || wrap.offsetWidth || 800;
    var full = wrap.classList.contains("cpop-canvas-full") || document.fullscreenElement === wrap;
    var h;
    if (full) {
      h = wrap.clientHeight || window.innerHeight;
    } else if (userCanvasH) {
      h = userCanvasH;
    } else {
      /* A tall figure may use all the available height; a wide one takes the
         height its aspect ratio needs. */
      h = Math.max(240, Math.min(availableCanvasHeight(wrap), Math.round(maxW * sz.h / sz.w)));
    }
    if (!full) {
      wrap._autoH = h;
      wrap.style.height = h + "px";
    }
    el.style.height = h + "px";
    el.style.width = "100%";
    var cw = el.clientWidth || maxW;
    var ch = el.clientHeight || h;
    var fit = Math.min(cw / sz.w, ch / sz.h);
    if (!isFinite(fit) || fit <= 0) fit = 1;
    s.fit = fit;
    if (resetUser || !s.user) {
      s.user = false;
      s.scale = fit;
      s.x = (cw - sz.w * fit) / 2;
      s.y = (ch - sz.h * fit) / 2;
    }
    applyCanvas(el);
  }

  function bindCanvas(el) {
    if (el.getAttribute("data-bound") === "1") return;
    el.setAttribute("data-bound", "1");
    var media = canvasMedia(el);
    whenMediaReady(media, function () { layoutCanvas(el, true); });
    el.addEventListener("wheel", function (ev) {
      ev.preventDefault();
      var s = canvasState(el);
      var factor = ev.deltaY < 0 ? 1.12 : 1 / 1.12;
      var next = s.scale * factor;
      s.scale = Math.min(s.fit * 8, Math.max(s.fit * 0.2, next));
      s.user = true;
      applyCanvas(el);
    }, { passive: false });
    el.addEventListener("pointerdown", function (ev) {
      if (ev.button !== 0) return;
      var s = canvasState(el);
      s.drag = true;
      s.user = true;
      s.sx = ev.clientX;
      s.sy = ev.clientY;
      s.ox = s.x;
      s.oy = s.y;
      el.setPointerCapture(ev.pointerId);
    });
    el.addEventListener("pointermove", function (ev) {
      var s = canvasState(el);
      if (!s.drag) return;
      s.x = s.ox + (ev.clientX - s.sx);
      s.y = s.oy + (ev.clientY - s.sy);
      applyCanvas(el);
    });
    el.addEventListener("pointerup", function () {
      canvasState(el).drag = false;
    });
    if (typeof ResizeObserver !== "undefined") {
      var wrap = el.closest(".cpop-canvas-wrap") || el;
      var ro = new ResizeObserver(function () {
        /* A height we did not set is the user dragging the resize handle. */
        if (!document.fullscreenElement && wrap._autoH && Math.abs(wrap.offsetHeight - wrap._autoH) > 3) {
          userCanvasH = wrap.offsetHeight;
        }
        layoutCanvas(el, false);
      });
      ro.observe(wrap);
    }
  }

  window.addEventListener("resize", function () {
    document.querySelectorAll(".cpop-canvas").forEach(function (el) { layoutCanvas(el, false); });
  });

  /* Buttons that start work stay disabled until the server is idle again. */
  var LOCK_SELECTOR = ".cpop-btn-go, .shiny-download-link, [id$='-cancel'], [id$='-rerun'], [id$='-dl_zip']";
  function lockButton(btn) {
    if (btn._cpopLocked) return;
    btn._cpopLocked = true;
    btn._cpopSawBusy = false;
    btn.classList.add("cpop-locked");
    btn.setAttribute("aria-disabled", "true");
    if (btn.tagName === "BUTTON") btn.disabled = true;
    var isDownload = btn.classList.contains("shiny-download-link");
    btn._cpopTimer = setTimeout(function () { unlockButton(btn); }, isDownload ? 2500 : 8000);
  }
  function unlockButton(btn) {
    if (!btn._cpopLocked) return;
    btn._cpopLocked = false;
    clearTimeout(btn._cpopTimer);
    btn.classList.remove("cpop-locked");
    btn.removeAttribute("aria-disabled");
    if (btn.tagName === "BUTTON") btn.disabled = false;
  }
  function unlockWhenIdle() {
    document.querySelectorAll(".cpop-locked").forEach(function (btn) {
      if (btn._cpopSawBusy && !btn.classList.contains("shiny-download-link")) unlockButton(btn);
    });
  }
  function markBusy() {
    document.querySelectorAll(".cpop-locked").forEach(function (btn) { btn._cpopSawBusy = true; });
  }

  function syncRecentPicked(tbl) {
    var inputId = tbl.getAttribute("data-picked-input");
    if (!inputId || !window.Shiny || !Shiny.setInputValue) return;
    var boxes = Array.prototype.map.call(
      tbl.querySelectorAll(".cpop-run-ck:checked"),
      function (el) { return el.getAttribute("data-session"); }
    );
    Shiny.setInputValue(inputId, boxes, {priority: "event"});
  }

  function bindRecentPicked() {
    document.querySelectorAll("table.cpop-recent").forEach(function (tbl) {
      if (tbl.getAttribute("data-bound-picked") === "1") return;
      tbl.setAttribute("data-bound-picked", "1");
      tbl.addEventListener("change", function (ev) {
        if (!ev.target || !ev.target.classList.contains("cpop-run-ck")) return;
        syncRecentPicked(tbl);
      });
      syncRecentPicked(tbl);
    });
  }

  function bindTools() {
    bindRecentPicked();
    document.querySelectorAll(".cpop-canvas").forEach(bindCanvas);
    document.querySelectorAll("[data-canvas-act]").forEach(function (btn) {
      if (btn.getAttribute("data-bound") === "1") return;
      btn.setAttribute("data-bound", "1");
      btn.addEventListener("click", function () {
        var wrap = btn.closest(".cpop-page") || document;
        var el = wrap.querySelector(".cpop-canvas");
        if (!el) return;
        var s = canvasState(el);
        var act = btn.getAttribute("data-canvas-act");
        if (act === "in") {
          s.scale = Math.min(s.fit * 8, s.scale * 1.2);
          s.user = true;
          applyCanvas(el);
        }
        if (act === "out") {
          s.scale = Math.max(s.fit * 0.2, s.scale / 1.2);
          s.user = true;
          applyCanvas(el);
        }
        if (act === "reset") {
          layoutCanvas(el, true);
        }
        if (act === "full") {
          var host = el.closest(".cpop-canvas-wrap") || el;
          if (document.fullscreenElement) {
            document.exitFullscreen();
          } else if (host.requestFullscreen) {
            host.requestFullscreen();
          }
        }
      });
    });
  }

  if (window.Shiny) {
    Shiny.addCustomMessageHandler("cpop-page", function (page) {
      showPage(page);
    });
    Shiny.addCustomMessageHandler("cpop-choose", function (src) {
      document.querySelectorAll(".cpop-ch").forEach(function (el) {
        var id = el.id || "";
        var on = (src === "snippy" && /src_snippy$/.test(id)) ||
          (src === "merged" && /src_merged$/.test(id));
        el.classList.toggle("on", !!on);
      });
    });
    Shiny.addCustomMessageHandler("cpop-scroll", function (id) {
      var el = document.getElementById(id);
      if (el && el.scrollIntoView) {
        el.scrollIntoView({ block: "start" });
      }
    });
    /* Move the highlight in the thumbnail rail without rebuilding it. */
    Shiny.addCustomMessageHandler("cpop-fig-on", function (msg) {
      var root = document.getElementById(msg.root);
      if (!root) return;
      root.querySelectorAll(".cpop-slide-thumb[data-fig-idx]").forEach(function (b) {
        var on = parseInt(b.getAttribute("data-fig-idx"), 10) === msg.idx;
        b.classList.toggle("on", on);
        if (on && b.scrollIntoView) b.scrollIntoView({ block: "nearest" });
      });
    });
    /* Progress bar and text of the run card; the elapsed time ticks client-side. */
    var progressTimer = null;
    var progressMsg = null;
    var progressFirstSeen = 0;
    /* Elements are looked up by id on every call, so a card that was rebuilt is
       still updated (no detached nodes held in a closure). */
    function paintProgress() {
      var msg = progressMsg;
      if (!msg) return false;
      var fill = document.getElementById(msg.fill);
      var line = document.getElementById(msg.line);
      if (!fill || !line) return false;
      if (msg.indeterminate) {
        fill.classList.add("indeterminate");
        fill.style.width = "";
      } else {
        fill.classList.remove("indeterminate");
        fill.style.width = msg.pct + "%";
      }
      var t0 = msg.started ? msg.started : progressFirstSeen;
      var sec = Math.max(0, Math.floor(Date.now() / 1000 - t0));
      var el = ("0" + Math.floor(sec / 60)).slice(-2) + ":" + ("0" + (sec % 60)).slice(-2);
      line.textContent = msg.label + " \u00b7 elapsed " + el;
      return true;
    }
    Shiny.addCustomMessageHandler("cpop-progress", function (msg) {
      if (!progressMsg || progressMsg.fill !== msg.fill || progressMsg.started !== msg.started) {
        progressFirstSeen = Date.now() / 1000;
      }
      progressMsg = msg;
      var tries = 0;
      (function first() {
        if (!paintProgress() && tries++ < 20) setTimeout(first, 100);
      })();
      if (!progressTimer) {
        progressTimer = setInterval(paintProgress, 1000);
      }
    });
    if (window.jQuery) {
      window.jQuery(document).on("shiny:busy", markBusy);
      window.jQuery(document).on("shiny:idle", unlockWhenIdle);
    }
  }

  document.addEventListener("click", function (ev) {
    var lockBtn = ev.target && ev.target.closest ? ev.target.closest(LOCK_SELECTOR) : null;
    if (lockBtn) {
      if (lockBtn._cpopLocked) {
        ev.preventDefault();
        ev.stopPropagation();
        return;
      }
      setTimeout(function () { lockButton(lockBtn); }, 0);
    }
    var figBtn = ev.target && ev.target.closest ? ev.target.closest("[data-fig-idx]") : null;
    if (figBtn && window.Shiny && Shiny.setInputValue) {
      var slide = figBtn.closest(".cpop-slide");
      var inputId = slide && slide.getAttribute("data-fig-input");
      if (inputId) {
        Shiny.setInputValue(inputId, parseInt(figBtn.getAttribute("data-fig-idx"), 10), {priority: "event"});
      }
    }
    var stepBtn = ev.target && ev.target.closest ? ev.target.closest("[data-fig-step]") : null;
    if (stepBtn && window.Shiny && Shiny.setInputValue) {
      var slide2 = stepBtn.closest(".cpop-slide");
      var inputId2 = slide2 && slide2.getAttribute("data-fig-input");
      if (inputId2) {
        Shiny.setInputValue(inputId2, stepBtn.getAttribute("data-fig-step"), {priority: "event"});
      }
    }
    var viewBtn = ev.target && ev.target.closest ? ev.target.closest("[data-view-idx]") : null;
    if (viewBtn && !viewBtn.disabled && window.Shiny && Shiny.setInputValue) {
      var slideV = viewBtn.closest(".cpop-slide");
      var viewInput = slideV && slideV.getAttribute("data-view-input");
      if (viewInput) {
        Shiny.setInputValue(viewInput, parseInt(viewBtn.getAttribute("data-view-idx"), 10), {priority: "event"});
      }
    }
    var tblBtn = ev.target && ev.target.closest ? ev.target.closest("[data-tbl-idx]") : null;
    if (tblBtn && window.Shiny && Shiny.setInputValue) {
      var slide3 = tblBtn.closest(".cpop-slide") || tblBtn.closest(".tab-content");
      var inputId3 = (slide3 && slide3.getAttribute("data-tbl-input")) || tblBtn.getAttribute("data-tbl-input");
      if (inputId3) {
        Shiny.setInputValue(inputId3, parseInt(tblBtn.getAttribute("data-tbl-idx"), 10), {priority: "event"});
      }
      var tabsId = (slide3 && slide3.getAttribute("data-tabs-input")) || tblBtn.getAttribute("data-tabs-input");
      if (tabsId) {
        Shiny.setInputValue(tabsId, "Tables", {priority: "event"});
      }
      var tabRoot = tblBtn.closest(".tabbable") || document;
      var tabLink = tabRoot.querySelector(".nav-tabs a[data-value='Tables'], .nav-link[data-value='Tables']");
      if (tabLink && typeof tabLink.click === "function") {
        tabLink.click();
      }
    }
  });

  document.addEventListener("keydown", function (ev) {
    var tag = (ev.target && ev.target.tagName) ? ev.target.tagName.toLowerCase() : "";
    if (tag === "input" || tag === "textarea" || tag === "select") return;
    var slide = document.querySelector(".tab-pane.active .cpop-slide[data-slide='figures']") ||
      document.querySelector(".cpop-slide[data-slide='figures']");
    if (!slide) return;
    var inputId = slide.getAttribute("data-fig-input");
    if (!inputId || !window.Shiny || !Shiny.setInputValue) return;
    if (ev.key === "ArrowUp" || ev.key === "PageUp") {
      ev.preventDefault();
      Shiny.setInputValue(inputId, "prev", {priority: "event"});
    }
    if (ev.key === "ArrowDown" || ev.key === "PageDown") {
      ev.preventDefault();
      Shiny.setInputValue(inputId, "next", {priority: "event"});
    }
  });

  /* QC report: counts and the "passed" toggle filter the checks table in the
     browser. The state lives on the page element (data-qcfilter): "issues" is the
     default (everything that did not pass), "all", or one status. */
  document.addEventListener("click", function (ev) {
    var el = ev.target && ev.target.closest ? ev.target.closest("[data-qcset]") : null;
    if (!el) return;
    var page = el.closest(".cpop-page");
    if (!page) return;
    var cur = page.getAttribute("data-qcfilter") || "issues";
    var want = el.getAttribute("data-qcset");
    if (el.classList.contains("cpop-qc-stat") && cur === want) want = "issues";
    page.setAttribute("data-qcfilter", want);
  });

  document.addEventListener("DOMContentLoaded", function () {
    var q = new URLSearchParams(window.location.search);
    var page = q.get("page");
    if (page === "m03" || page === "m04") page = "hotspots";
    if (page === "settings" || page === "preferences") page = "prefs";
    if (page) {
      showPage(page);
    }
    setInterval(truncateSelectize, 400);
    setInterval(bindTools, 800);
    setInterval(syncFigCards, 400);
    document.addEventListener("change", function (ev) {
      var inp = ev.target && ev.target.closest ? ev.target.closest(".cpop-fig .ck input") : null;
      if (!inp) return;
      var fig = inp.closest(".cpop-fig");
      if (fig) fig.classList.toggle("on", !!inp.checked);
    });
    document.addEventListener("fullscreenchange", function () {
      document.querySelectorAll(".cpop-canvas").forEach(function (el) {
        var host = el.closest(".cpop-canvas-wrap") || el;
        host.classList.toggle("cpop-canvas-full", document.fullscreenElement === host);
        layoutCanvas(el, true);
      });
    });
  });
})();
