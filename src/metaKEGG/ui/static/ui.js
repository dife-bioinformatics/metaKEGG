"use strict";

const $ = (id) => document.getElementById(id);
const form = $("analysis-form");
const runButton = $("run-button");
let analyses = {};
let analysis = "gene_expression";
let usingExample = false;
let running = false;

function element(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text !== undefined) node.textContent = text;
  return node;
}

function showError(message) {
  const node = $("form-error");
  node.textContent = message;
  node.hidden = !message;
}

function selectAnalysis(name) {
  analysis = name;
  usingExample = false;
  showError("");
  renderForm();
}

function renderCatalog() {
  const groups = new Map();
  for (const [name, details] of Object.entries(analyses)) {
    if (!groups.has(details.group)) {
      const group = element("div", "catalog-group");
      group.append(element("p", "catalog-label", details.group));
      $("analysis-nav").append(group);
      const options = document.createElement("optgroup");
      options.label = details.group;
      $("analysis-select").append(options);
      groups.set(details.group, { group, options });
    }
    const { group, options } = groups.get(details.group);
    const button = element("button", "nav-item", details.label);
    button.type = "button";
    button.dataset.analysis = name;
    button.addEventListener("click", () => selectAnalysis(name));
    group.append(button);
    options.append(new Option(details.label, name));
  }
}

function control(spec, overrides = {}) {
  const value = Object.hasOwn(overrides, spec.name) ? overrides[spec.name] : spec.default;
  const compounds = spec.kind === "compound_list";
  const input = document.createElement(compounds ? "textarea" : "input");
  input.id = spec.name;
  input.name = spec.name;

  if (spec.kind === "checkbox") {
    const label = element("label", "check-field");
    input.type = "checkbox";
    input.checked = Boolean(value);
    label.append(input, document.createTextNode(spec.label));
    return label;
  }

  const field = element("div", "field");
  const label = element("label", "", spec.label);
  label.htmlFor = input.id;
  field.append(label, input);
  if (compounds) {
    const hint = element("small", "field-hint", "Enter one KEGG compound ID or exact pathway label per line.");
    hint.id = `${input.id}-hint`;
    input.setAttribute("aria-describedby", hint.id);
    input.placeholder = "C00031";
    input.rows = 2;
    input.value = value ?? "";
    field.append(hint);
    return field;
  }

  input.type = ["integer", "probability"].includes(spec.kind) ? "number" : "text";
  if (input.type === "number") {
    input.min = "0";
    input.step = spec.kind === "integer" ? "1" : "any";
    if (spec.kind === "probability") input.max = "1";
    input.placeholder = "No cutoff";
  } else if (spec.kind === "optional") {
    input.placeholder = "Optional";
  } else {
    input.required = true;
  }
  input.value = value ?? "";
  return field;
}

function fieldGrid(fields, className = "", overrides = {}) {
  const grid = element("div", `field-grid ${className}`);
  for (const field of fields) grid.append(control(field, overrides));
  return grid;
}

function inputFiles({ name, label, accept, multiple = false, exampleFiles = [] }) {
  const layout = document.createElement("div");
  const drop = element("div", "dropzone");
  const icon = element("span", "file-icon");
  icon.setAttribute("aria-hidden", "true");
  const text = document.createElement("div");
  const title = element("p", "file-title");
  const caption = element("span", "file-caption", accept.split(",").join(", "));
  text.append(title, caption);
  drop.append(icon, text);
  layout.append(drop);

  const labels = element("div", "file-labels");
  if (multiple) layout.append(labels);

  function showFiles(names) {
    title.textContent = names.length ? names.join(", ") : label;
    labels.replaceChildren();
    if (multiple) {
      names.forEach((file, i) => {
        const labelField = control({
          name: `workbook-label-${i}`, label: `Label for ${file}`,
          default: file.replace(/\.[^.]+$/, "").replaceAll("+", "-"), kind: "text",
        });
        labelField.querySelector("input").name = "input_label";
        labels.append(labelField);
      });
    }
  }

  showFiles(exampleFiles);
  if (exampleFiles.length) {
    drop.classList.add("example");
    caption.textContent = exampleFiles.length > 1 ? "Bundled example workbooks" : "Bundled example file";
    return layout;
  }

  const input = document.createElement("input");
  input.type = "file";
  input.name = name;
  input.accept = accept;
  input.multiple = multiple;
  input.required = true;
  input.setAttribute("aria-label", label);
  input.addEventListener("change", () => {
    showError("");
    showFiles(Array.from(input.files, (file) => file.name));
  });
  drop.addEventListener("dragover", (event) => {
    event.preventDefault();
    drop.classList.add("dragover");
  });
  drop.addEventListener("dragleave", () => drop.classList.remove("dragover"));
  drop.addEventListener("drop", (event) => {
    event.preventDefault();
    drop.classList.remove("dragover");
    const files = event.dataTransfer.files;
    if (!files.length) return;
    if (!multiple && files.length > 1) {
      showError("Choose one file for this input.");
      return;
    }
    input.files = files;
    input.dispatchEvent(new Event("change"));
  });
  drop.append(input);
  return layout;
}

function section(title, content) {
  const container = element("section", "config-section");
  container.append(element("h3", "", title), content);
  return container;
}

function renderForm() {
  const spec = analyses[analysis];
  const example = usingExample ? spec.example : null;
  $("analysis-title").textContent = spec.label;
  $("analysis-description").textContent = spec.description;
  $("analysis-select").value = analysis;
  $("example-button").hidden = !spec.example;
  $("example-button").textContent = example ? "Use my files" : "Load example";
  for (const button of $("analysis-nav").querySelectorAll("button")) {
    const selected = button.dataset.analysis === analysis;
    button.classList.toggle("active", selected);
    button.setAttribute("aria-pressed", String(selected));
  }

  const root = $("analysis-fields");
  root.replaceChildren(
    section(spec.multiple ? "Excel workbooks" : "Excel workbook", inputFiles({
      name: "workbooks", label: spec.multiple ? "Choose or drop two or more workbooks" : "Choose or drop a workbook",
      accept: ".xlsx,.xls,.xlsm", multiple: spec.multiple, exampleFiles: example?.workbooks,
    })),
    section("Workbook layout", fieldGrid(spec.workbook_fields)),
  );

  if (spec.filter_fields.length) root.append(section("Pathway filters", fieldGrid(spec.filter_fields, "filters")));

  for (const metadata of spec.metadata) {
    const content = inputFiles({
      name: metadata.name, label: `Choose or drop a ${metadata.label} file`,
      accept: ".xlsx,.xls,.csv,.tsv", exampleFiles: example ? [example.metadata[metadata.name]] : [],
    });
    content.append(fieldGrid(metadata.fields, "metadata-settings", example?.values));
    root.append(section(`${metadata.label} metadata`, content));
  }

  if (spec.metabolomics_fields.length) {
    root.append(section("Metabolomics / Lipidomics", control(spec.metabolomics_fields[0])));
  }

  const exportSettings = element("details", "config-section");
  exportSettings.append(element("summary", "", "Export options"), fieldGrid(spec.export_fields));
  root.append(exportSettings);
}

async function request(url, options) {
  const response = await fetch(url, options);
  if (!response.ok) {
    const body = await response.json().catch(() => ({}));
    throw new Error(typeof body.detail === "string" ? body.detail : "The local metaKEGG server could not complete the request.");
  }
  return response.json();
}

function setRunning(value) {
  running = value;
  runButton.disabled = value;
  runButton.textContent = value ? "Running…" : "Run analysis";
}

function renderResults(id, job) {
  const actions = $("result-actions");
  const base = `/api/runs/${id}`;
  const messages = {
    queued: "Waiting for the local worker.",
    running: "Fetching pathway data and generating results.",
    success: `${job.files.length} files ready to download.`,
    failed: job.error || "The analysis failed. Open the pipeline log for details.",
  };
  const labels = { queued: "Queued", running: "Running", success: "Complete", failed: "Failed" };
  $("result-empty").hidden = true;
  $("run-progress").hidden = false;
  $("job-title").textContent = job.analysis;
  if ($("job-message").textContent !== messages[job.status]) $("job-message").textContent = messages[job.status];
  const pill = $("status-pill");
  if (pill.dataset.state !== job.status) pill.textContent = labels[job.status];
  pill.dataset.state = job.status;
  $("busy").hidden = !["queued", "running"].includes(job.status);
  const log = $("job-log");
  const newLog = (job.logs || []).join("\n");
  if (log.textContent !== newLog) {
    const following = log.scrollHeight - log.scrollTop - log.clientHeight < 22;
    log.textContent = newLog;
    if (following) log.scrollTop = log.scrollHeight;
  }

  actions.hidden = job.status !== "success";
  actions.replaceChildren();
  if (job.status !== "success") return;

  const download = element("a", "button primary", "Download results ZIP");
  download.href = `${base}/download`;
  actions.append(download);

  const pdfs = job.files.filter((name) => name.endsWith(".pdf") && !name.endsWith("_map.pdf"));
  if (pdfs.length) {
    const field = element("div", "field");
    const label = element("label", "", "Pathway PDF");
    label.htmlFor = "pathway-pdf";
    const select = element("select");
    select.id = "pathway-pdf";
    for (const name of pdfs) select.append(new Option(name.replace(/\.pdf$/, "").replaceAll("_", " "), name));
    field.append(label, select);
    actions.append(field);
    const preview = element("button", "button secondary", "Preview PDF");
    preview.type = "button";
    preview.addEventListener("click", () => {
      $("preview-title").textContent = select.value.replace(/\.pdf$/, "").replaceAll("_", " ");
      const url = `${base}/files/${encodeURIComponent(select.value)}`;
      $("preview-frame").src = url;
      $("open-preview-file").href = url;
      $("preview-dialog").showModal();
    });
    actions.append(preview);
  }

  const files = element("details", "log-details");
  const list = element("ul", "result-files");
  for (const name of job.files) {
    const link = element("a", "", name);
    link.href = `${base}/files/${encodeURIComponent(name)}`;
    link.download = name;
    const row = element("li");
    row.append(link);
    list.append(row);
  }
  files.append(element("summary", "", "Individual files"), list);
  actions.append(files);
}

async function followRun(id) {
  setRunning(true);
  try {
    const job = await request(`/api/runs/${id}`);
    renderResults(id, job);
    if (job.status === "queued" || job.status === "running") {
      window.setTimeout(() => followRun(id), 850);
    } else {
      setRunning(false);
    }
  } catch (error) {
    setRunning(false);
    sessionStorage.removeItem("metakegg-run");
    showError(error.message);
  }
}

form.addEventListener("submit", async (event) => {
  event.preventDefault();
  if (running) return;
  showError("");
  const body = new FormData(form);
  body.set("analysis", analysis);
  if (usingExample) body.set("example", "1");
  setRunning(true);
  try {
    const { id } = await request("/api/runs", { method: "POST", headers: { "X-MetaKEGG-UI": "1" }, body });
    sessionStorage.setItem("metakegg-run", id);
    renderResults(id, { status: "queued", files: [], logs: [], analysis: analyses[analysis].label });
    await followRun(id);
  } catch (error) {
    setRunning(false);
    showError(error.message);
  }
});

$("analysis-select").addEventListener("change", (event) => selectAnalysis(event.target.value));
$("example-button").addEventListener("click", () => {
  usingExample = !usingExample;
  showError("");
  renderForm();
});
$("open-help").addEventListener("click", () => $("help-dialog").showModal());
$("preview-dialog").addEventListener("close", () => $("preview-frame").removeAttribute("src"));

async function initialize() {
  try {
    analyses = await request("/api/analyses");
    renderCatalog();
    renderForm();
    runButton.disabled = false;
    const recent = sessionStorage.getItem("metakegg-run");
    if (recent) await followRun(recent);
  } catch (error) {
    $("analysis-fields").textContent = "";
    showError(error.message);
  }
}

initialize();
