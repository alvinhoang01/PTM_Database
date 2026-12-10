"use strict";

const byId = (id) => document.getElementById(id);
const dateFormat = new Intl.DateTimeFormat(undefined, { dateStyle: "medium", timeStyle: "short" });
let historyCursors = [null];
let nextCursor = null;
let busy = false;

function displayStatus(text, isError = false) {
  const status = byId("status");
  status.textContent = text;
  status.classList.toggle("error", isError);
}

function setBusy(value) {
  busy = value;
  byId("refresh").disabled = value;
  byId("previous").disabled = value || historyCursors.length < 2;
  byId("next").disabled = value || !nextCursor;
  byId("files").querySelectorAll("button").forEach((button) => { button.disabled = value; });
}

function formatSize(bytes) {
  const units = ["B", "KiB", "MiB", "GiB", "TiB"];
  let size = bytes;
  let unit = 0;
  while (size >= 1024 && unit < units.length - 1) {
    size /= 1024;
    unit++;
  }
  return size.toLocaleString(undefined, { maximumFractionDigits: 1 }) + " " + units[unit];
}

async function checkResponse(response) {
  if (response.redirected || response.status === 401 || response.status === 403) {
    throw new Error("Reload this page and sign in with the authorized email address.");
  }
  if (!response.ok) {
    const data = await response.json().catch(() => ({}));
    throw new Error(typeof data.detail === "string" ? data.detail : "The request failed. Please try again.");
  }
}

function fileUrl(endpoint, key) {
  const url = new URL(endpoint, window.location.href);
  url.searchParams.set("key", key);
  return url;
}

function fileRow(file) {
  const row = document.createElement("tr");
  const fileCell = row.insertCell();
  fileCell.textContent = file.name;
  const location = document.createElement("small");
  const context = file.key.split("/").slice(1, -1).filter((part) => /^(org|pi|user)=/.test(part));
  location.textContent = context.join(" · ");
  fileCell.append(location);
  row.insertCell().textContent = formatSize(file.size);
  const time = document.createElement("time");
  time.dateTime = file.modified;
  time.textContent = dateFormat.format(new Date(file.modified));
  row.insertCell().append(time);

  const actions = row.insertCell();
  const download = document.createElement("a");
  download.className = "download";
  download.href = fileUrl("download", file.key);
  download.textContent = "Download";
  download.setAttribute("aria-label", "Download " + file.name);
  const remove = document.createElement("button");
  remove.className = "danger";
  remove.type = "button";
  remove.textContent = "Delete";
  remove.setAttribute("aria-label", "Delete " + file.name);
  remove.addEventListener("click", () => deleteFile(file));
  actions.append(download, remove);
  return row;
}

async function loadPage(cursors, notice = "") {
  if (busy) return;
  setBusy(true);
  displayStatus("Loading files…");
  const url = new URL("files", window.location.href);
  const cursor = cursors[cursors.length - 1];
  if (cursor) url.searchParams.set("cursor", cursor);
  try {
    const response = await fetch(url, { cache: "no-store" });
    await checkResponse(response);
    const page = await response.json();
    byId("files").replaceChildren(...page.files.map(fileRow));
    historyCursors = cursors;
    nextCursor = page.next_cursor;
    byId("table-wrap").hidden = !page.files.length;
    byId("pages").hidden = historyCursors.length === 1 && !nextCursor;
    byId("page-number").textContent = "Page " + historyCursors.length;
    const count = page.files.length;
    const emptyMessage = nextCursor ? "No files on this page." : "No uploaded files on this page.";
    displayStatus(notice + (count ? count + (count === 1 ? " file on this page." : " files on this page.") : emptyMessage));
  } catch (error) {
    displayStatus(notice + error.message, true);
  } finally {
    setBusy(false);
  }
}

async function deleteFile(file) {
  if (busy || !window.confirm("Permanently delete this upload?\n\n" + file.key)) return;
  setBusy(true);
  displayStatus("Deleting " + file.name + "…");
  try {
    const response = await fetch(fileUrl("files", file.key), {
      method: "DELETE",
      headers: { "X-Confirm-Delete": "yes" },
    });
    await checkResponse(response);
  } catch (error) {
    displayStatus(error.message, true);
    setBusy(false);
    return;
  }
  setBusy(false);
  await loadPage([null], "Deleted " + file.name + ". ");
}

byId("refresh").addEventListener("click", () => loadPage([null]));
byId("previous").addEventListener("click", () => loadPage(historyCursors.slice(0, -1)));
byId("next").addEventListener("click", () => loadPage([...historyCursors, nextCursor]));
loadPage([null]);
