// Reader for the two GSE166648 snRNA CSV files. Run locally in a worker.
function readStudy() {
  async function* lines(file, spans) {
    // A GEO download contains multiple gzip members. Decode each selected range separately.
    for (const [start, end] of spans) yield* unpack(file.slice(start, end));
  }
  async function* unpack(file) {
    const reader = file.stream().pipeThrough(new DecompressionStream("gzip"))
      .pipeThrough(new TextDecoderStream()).getReader();
    let tail = "";
    while (true) {
      const {done, value} = await reader.read();
      if (done) break;
      const parts = value.split("\n");
      parts[0] = tail + parts[0];
      tail = parts.pop();
      if (tail.length > 5000000) throw Error("Unexpected row length. Check the files.");
      for (const line of parts) yield line.trimEnd();
    }
    if (tail) yield tail.trimEnd();
  }

  // ID, sample and label fields in this release have no embedded commas.
  const fields = line => line.split(",").map(s => s.replace(/^"|"$/g, ""));
  const labels = {V:"Saline", S:"Semaglutide", W:"Weight-matched"};

  async function analyse({meta, matrix, gene, metaSpans, matrixSpans}) {
    const ids = [], samples = [], mice = new Map();
    let columns;
    for await (const line of lines(meta, metaSpans)) {
      const row = fields(line);
      if (!columns) {
        columns = row;
        if (!row.includes("sample") || !row.includes("cell.type"))
          throw Error("Select the metadata file first.");
        continue;
      }
      const sample = row[columns.indexOf("sample")];
      if (!row[0] || !/^\d+[VSW]$/.test(sample)) throw Error("Check the metadata file.");
      ids.push(row[0]);
      const neuron = row[columns.indexOf("cell.type")] === "Neurons";
      samples.push(neuron ? sample : null);
      if (neuron && !mice.has(sample))
        mice.set(sample, {group:labels[sample.slice(-1)], n:0, hits:0, sum:0});
    }
    if (ids.length !== 72128 || new Set(ids).size !== ids.length || mice.size !== 20)
      throw Error("Expected 72,128 unique nuclei and 20 mice. Check the metadata.");

    let lineNumber = 0, found = false;
    for await (const line of lines(matrix, matrixSpans)) {
      if (lineNumber++ === 0) {
        const header = fields(line).slice(1);
        if (header.length !== ids.length || ids.some((id,i) => id !== header[i]))
          throw Error("Nucleus IDs do not match. Use the two original GSE166648 files.");
        continue;
      }
      if (line.slice(0, line.indexOf(",")).replace(/^"|"$/g, "") !== gene) continue;
      const row = fields(line).slice(1);
      if (found || row.length !== ids.length) throw Error("Invalid or duplicate gene row.");
      found = true;
      row.forEach((raw, i) => {
        const x = Number(raw);
        if (!raw.trim() || !Number.isFinite(x) || x < 0) throw Error("Invalid expression value.");
        if (!samples[i]) return;
        const mouse = mice.get(samples[i]);
        mouse.n++;
        mouse.hits += Number(x > 0);
        mouse.sum += x;
      });
    }
    if (!found) throw Error("Gene not found. Check capitalization or try Sstr5.");
    const rows = ["All mice", ...Object.values(labels)].map(condition => {
      const group = [...mice.values()].filter(m => condition === "All mice" || m.group === condition);
      const sum = fn => group.reduce((total,m) => total + fn(m), 0);
      const nuclei = sum(m => m.n), detected = sum(m => m.hits);
      return {dataset:"GSE166648", population:"Neurons", gene, condition, mice:group.length,
        nuclei, detected, pooled_pct:100*detected/nuclei,
        mean_mouse_pct:sum(m => 100*m.hits/m.n)/group.length, mean_normalized:sum(m => m.sum)/nuclei};
    });
    if (rows[0].nuclei !== 49392 || rows.map(r => r.mice).join() !== "20,6,7,7")
      throw Error("Unexpected neuron or group totals. Check the source files.");
    if (typeof examples !== "undefined" && Object.hasOwn(examples, gene)) {
      for (const [i,row] of rows.entries()) {
        for (const key of Object.keys(row)) {
          if (typeof row[key] === "number" && Math.abs(row[key] - examples[gene][i][key]) > 1e-9)
            throw Error("Result differs from the verified example. Check both files.");
        }
      }
    }
    return rows;
  }
  self.onmessage = async e => {
    try { postMessage({rows:await analyse(e.data)}); }
    catch (err) { postMessage({error:err.message + " Use the original .csv.gz downloads."}); }
  };
}

const $ = id => document.getElementById(id);
const localMode = () => $("form").elements.source.value === "local";
const fmt = n => n.toLocaleString("en-US");
const pct = x => x > 0 && x < 0.005 ? "<0.005" : x.toFixed(2);
let worker, current;
function resetView() {
  worker?.terminate();
  $("run").disabled = false;
  $("result").hidden = true;
  $("status").textContent = "";
  $("practice").hidden = localMode();
  $("local").hidden = !localMode();
  $("run").textContent = localMode() ? "Run analysis" : "Show results";
}
$("form").oninput = resetView;
window.addEventListener("pageshow", resetView);
function show(rows) {
  current = rows;
  const r = rows[0];
  $("origin").textContent = localMode() ? "Calculated from GEO files" : "Worked example";
  $("headline").textContent = r.gene + " RNA detected in " + pct(r.pooled_pct) + "% of neuronal nuclei";
  $("numbers").textContent = fmt(r.detected) + " of " + fmt(r.nuclei) + " neuronal nuclei from " + r.mice + " mice";
  $("rows").replaceChildren();
  for (const row of rows) {
    const tr = $("rows").insertRow();
    for (const value of [row.condition,row.mice,fmt(row.nuclei),fmt(row.detected),
                          pct(row.pooled_pct),pct(row.mean_mouse_pct)]) tr.insertCell().textContent = value;
  }
  $("expression").textContent = "Mean normalized expression across all neuronal nuclei, including zeros: " +
    Number(r.mean_normalized.toPrecision(4)) + ".";
  $("result").hidden = false;
}
$("form").onsubmit = event => {
  event.preventDefault();
  resetView();
  const status = message => $("status").textContent = message;
  if (!localMode()) {
    if (typeof examples === "undefined") return status("Extract the entire ZIP and open Start.html inside the folder.");
    return show(examples[$("example").value]);
  }
  const gene = $("gene").value.trim();
  const meta = $("meta").files[0], matrix = $("matrix").files[0];
  if (!meta || !matrix) return status("Choose both compressed GEO files.");
  if (!/^GSE166648_snRNA_metadata( \(\d+\))?\.csv\.gz$/.test(meta.name) ||
      !/^GSE166648_snRNA_normdata( \(\d+\))?\.csv\.gz$/.test(matrix.name))
    return status("Choose metadata first and normdata second. Keep the original filenames.");
  if (!/^[A-Za-z][A-Za-z0-9._-]*$/.test(gene)) return status("Enter a mouse gene symbol such as Sstr5.");
  if (!window.DecompressionStream || !window.TextDecoderStream) return status("Use a current version of Chrome or Edge.");
  const saved = typeof examples === "undefined" ? {} : examples;
  const code = "const examples=" + JSON.stringify(saved) + ";(" + readStudy.toString() + ")()";
  const url = URL.createObjectURL(new Blob([code], {type:"text/javascript"}));
  worker = new Worker(url);
  URL.revokeObjectURL(url);
  $("run").disabled = true;
  status("Reading files. Keep this tab open…");
  worker.onerror = () => { resetView(); status("Could not read files. Try Chrome or Edge and check both downloads."); };
  worker.onmessage = ({data}) => {
    if (data.status) return status(data.status);
    resetView();
    if (data.error) return status(data.error);
    show(data.rows);
    $("result").scrollIntoView({block:"nearest"});
  };
  if (typeof geneIndex === "undefined") {
    resetView();
    return status("Extract the entire ZIP, including gene_index.js.");
  }
  if (meta.size !== geneIndex.meta.at(-1)[1] || matrix.size !== geneIndex.blocks.at(-1)[1]) {
    resetView();
    return status("Unexpected file size. Check that both GEO downloads finished.");
  }
  if (!Object.hasOwn(geneIndex.genes, gene)) {
    resetView();
    return status("Gene not found. Check capitalization or try Sstr5.");
  }
  const span = geneIndex.blocks[geneIndex.genes[gene]];
  worker.postMessage({meta,matrix,gene,metaSpans:geneIndex.meta,matrixSpans:[geneIndex.header,span]});
};
$("save").onclick = () => {
  const source = localMode() ? "files" : "example";
  const csv = [Object.keys(current[0]).concat("source"), ...current.map(r => Object.values(r).concat(source))]
    .map(row => row.join(",")).join("\r\n") + "\r\n";
  const link = document.createElement("a");
  link.download = "GSE166648_" + current[0].gene + "_" + source + ".csv";
  link.href = URL.createObjectURL(new Blob([csv], {type:"text/csv"}));
  link.click();
  setTimeout(() => URL.revokeObjectURL(link.href), 5000);
};
$("print").onclick = () => window.print();
