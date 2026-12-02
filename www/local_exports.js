// A directory handle is granted by the browser for this tab and forgotten on reload.
(() => {
  "use strict";
  let directory = null;
  const byId = (id) => document.getElementById(id);
  const report = (message) => { byId("export-state").textContent = message; };

  function filename(response) {
    const disposition = response.headers.get("Content-Disposition") || "";
    const encoded = /filename\*=UTF-8''([^;]+)/i.exec(disposition);
    const plain = /filename="([^"]+)"|filename=([^;]+)/i.exec(disposition);
    const name = encoded ? decodeURIComponent(encoded[1].trim()) :
      plain ? (plain[1] || plain[2]).trim() : "";
    if (!name || name === "." || name === ".." || /[/\\\x00-\x1f]/.test(name))
      throw new Error("The server did not return a usable download filename.");
    return name;
  }

  async function save(link, destination) {
    const response = await fetch(link.href, { credentials: "same-origin" });
    if (!response.ok || !response.body) throw new Error("The download could not be read.");
    const name = filename(response);
    // Unique file names avoid replacing existing files, even for simultaneous downloads.
    const key = crypto.randomUUID();
    const dot = name.lastIndexOf(".");
    const target = dot > 0 ? name.slice(0, dot) + "-" + key + name.slice(dot) : name + "-" + key;
    const file = await destination.getFileHandle(target, { create: true });
    const stream = await file.createWritable();
    await response.body.pipeTo(stream);
    report("Saved " + target + " in " + destination.name + ".");
  }

  document.addEventListener("DOMContentLoaded", () => {
    const pick = byId("export-pick");
    const clear = byId("export-clear");
    if (!pick || !clear) return;
    if (typeof window.showDirectoryPicker !== "function") {
      pick.disabled = true;
      byId("export-subfolder").disabled = true;
      report("This browser uses its Downloads location. Enable “Ask where to save each file” in browser settings to choose or create a folder.");
    }
    pick.addEventListener("click", async () => {
      const subfolder = byId("export-subfolder").value.trim();
      if (subfolder === "." || subfolder === ".." || /[/\\\x00-\x1f]/.test(subfolder)) {
        report("Enter a single subfolder name."); return;
      }
      try {
        let chosen = await window.showDirectoryPicker({ mode: "readwrite" });
        if (subfolder) chosen = await chosen.getDirectoryHandle(subfolder, { create: true });
        directory = chosen;
        clear.hidden = false;
        report("Downloads in this tab will be saved in " + chosen.name + ".");
      } catch (e) {
        if (e.name !== "AbortError") report("Folder access is unavailable in this view. Open the app in its own browser tab or choose the destination in your browser’s download settings.");
      }
    });
    clear.addEventListener("click", () => {
      directory = null; clear.hidden = true; report("Downloads use your browser settings.");
    });
  });

  document.addEventListener("click", (event) => {
    const link = event.target.closest && event.target.closest("a.shiny-download-link");
    if (!link || !directory || event.defaultPrevented || event.button !== 0 ||
        event.ctrlKey || event.metaKey || event.shiftKey || event.altKey ||
        !link.hasAttribute("href") || link.classList.contains("disabled") ||
        new URL(link.href).origin !== location.origin) return;
    event.preventDefault();
    const dest = directory;
    save(link, dest).catch((e) => {
      const msg = "Could not save to " + dest.name + ". " + e.message + " Click Download again to use the browser.";
      directory = null;
      byId("export-clear").hidden = true;
      report(msg);
      window.alert(msg);
    });
  });
})();
