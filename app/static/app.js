(() => {
  "use strict";

  const ALPHABET = "ABCDEFGHIJKLMNOPQRST";
  const MAX_BYTES = 30 * 1024 * 1024;
  const EXAMPLE_DNA =
    "ATGGGCATTGTGGAACAGTGCTGCACCAGCATCTGCAGCCTCTACCAGCTGGAAAACTACTGCAACTAA";
  const MAX_PREDICTION_LENGTH = 400;
  const AA_NAMES = {
    A: "Alanine",
    R: "Arginine",
    N: "Asparagine",
    D: "Aspartic acid",
    C: "Cysteine",
    E: "Glutamic acid",
    Q: "Glutamine",
    G: "Glycine",
    H: "Histidine",
    I: "Isoleucine",
    L: "Leucine",
    K: "Lysine",
    M: "Methionine",
    F: "Phenylalanine",
    P: "Proline",
    S: "Serine",
    T: "Threonine",
    W: "Tryptophan",
    Y: "Tyrosine",
    V: "Valine",
    "*": "Stop codon",
    X: "Ambiguous / unknown",
  };
  const BASE_COLORS = {
    A: "#0d9488",
    C: "#2563eb",
    G: "#7c3aed",
    T: "#d97706",
    U: "#e11d48",
    N: "#94a3b8",
  };
  const AA_ORDER = "ACDEFGHIKLMNPQRSTVWY".split("");
  const AA_COLORS = {
    A: "#0d9488",
    C: "#2563eb",
    D: "#dc2626",
    E: "#b91c1c",
    F: "#7c3aed",
    G: "#059669",
    H: "#0891b2",
    I: "#65a30d",
    K: "#0284c7",
    L: "#4d7c0f",
    M: "#ca8a04",
    N: "#9333ea",
    P: "#d97706",
    Q: "#c026d3",
    R: "#1d4ed8",
    S: "#0f766e",
    T: "#a16207",
    V: "#16a34a",
    W: "#6d28d9",
    Y: "#b45309",
    X: "#94a3b8",
  };
  const FALLBACK_COLOR = "#94a3b8";

  const state = {
    mode: "id",
    file: null,
    last: null,
    sequence: null,
    sequenceRun: 0,
    prediction: null,
    predicting: false,
    viewer: null,
    toastTimer: null,
  };

  const $ = (selector, root = document) => root.querySelector(selector);
  const $$ = (selector, root = document) =>
    Array.from(root.querySelectorAll(selector));

  const form = $("#analyze-form");
  const pdbInput = $("#pdb-id");
  const pasteInput = $("#paste-input");
  const fileInput = $("#file-input");
  const dropzone = $("#dropzone");
  const fileName = $("#file-name");
  const statusNode = $("#status");
  const toastNode = $("#toast");
  const results = $("#results");
  const tableBody = $("#table-body");
  const dnaInput = $("#dna-input");
  const dnaName = $("#dna-name");
  const dnaStrand = $("#dna-strand");
  const dnaFrame = $("#dna-frame");
  const dnaStop = $("#dna-stop");
  const dogma = $("#central-dogma");
  const privacyAck = $("#privacy-ack");
  const predictButton = $("#predict-button");
  const predictionStatus = $("#prediction-status");

  // ------------------------------------------------------------- helpers

  function el(tag, className, text) {
    const node = document.createElement(tag);
    if (className) node.className = className;
    if (text !== undefined && text !== null) node.textContent = text;
    return node;
  }

  function tokenColor(token) {
    if (!token || token === "-") return { bg: "#eef1f6", fg: "#98a2b3" };
    const index = ALPHABET.indexOf(token);
    if (index < 0) return { bg: "#eef1f6", fg: "#667085" };
    const hue = Math.round(index * (360 / ALPHABET.length));
    return {
      bg: `hsl(${hue} 72% 92%)`,
      fg: `hsl(${hue} 55% 30%)`,
    };
  }

  function tokenChip(token, legendItem) {
    const span = el("span", "token", token);
    const color = tokenColor(token);
    span.style.background = color.bg;
    span.style.color = color.fg;
    if (legendItem) {
      span.title =
        `Type ${token} · curvature ${legendItem.curvature[0]}° to ` +
        `${legendItem.curvature[1]}°, twist ${legendItem.twist[0]}° to ` +
        `${legendItem.twist[1]}° (${legendItem.count}×)`;
    } else if (token === "-") {
      span.title = "Terminal residue: not enough neighbours for a full window";
    }
    return span;
  }

  function tokenStrip(chain) {
    const wrap = el("div", "token-strip");
    const tokens = Array.from(chain.three_di || "");
    const legendMap = Object.fromEntries(
      (chain.legend || []).map((item) => [item.token, item])
    );
    const limit = 240;

    tokens.slice(0, limit).forEach((token) => {
      wrap.appendChild(tokenChip(token, legendMap[token]));
    });
    if (tokens.length > limit) {
      wrap.appendChild(el("span", "token-more", `+${tokens.length - limit} more`));
    }
    if (!tokens.length) {
      wrap.appendChild(el("span", "token-more", "No encodable residues"));
    }
    return wrap;
  }

  function statPill(label, value) {
    const pill = el("span", "stat-pill");
    pill.appendChild(document.createTextNode(`${label} `));
    pill.appendChild(el("strong", "", value));
    return pill;
  }

  function detailBlock(label, content) {
    const block = el("div", "detail-block");
    block.appendChild(el("div", "detail-label", label));
    block.appendChild(content);
    return block;
  }

  function compositionBlock(composition, total, kind) {
    const wrap = el("div");
    const bar = el("div", "composition-bar");
    const key = el("div", "composition-key");
    const isProtein = kind === "Protein";
    const palette = isProtein ? AA_COLORS : BASE_COLORS;
    const known = isProtein
      ? [...AA_ORDER, "X", "B", "Z", "U", "O"]
      : ["A", "C", "G", "T", "U", "N"];
    const extras = Object.keys(composition).filter(
      (unit) => !known.includes(unit)
    );
    let any = false;

    [...known, ...extras].forEach((unit) => {
      const count = composition[unit] || 0;
      if (!count) return;
      any = true;
      const pct = total ? (count / total) * 100 : 0;
      const color = palette[unit] || FALLBACK_COLOR;

      const segment = el("span", "composition-seg");
      segment.style.width = `${pct}%`;
      segment.style.background = color;
      segment.title = `${unit}: ${count} (${pct.toFixed(1)}%)`;
      bar.appendChild(segment);

      const keyItem = el("span");
      const dot = el("span", "base-dot");
      dot.style.background = color;
      keyItem.appendChild(dot);
      keyItem.appendChild(
        document.createTextNode(`${unit} ${pct.toFixed(0)}% · ${count}`)
      );
      key.appendChild(keyItem);
    });

    if (!any) {
      bar.appendChild(el("span", "composition-seg"));
    }
    wrap.append(bar, key);
    return wrap;
  }

  function buildDetails(chain, structureId) {
    const grid = el("div", "detail-grid");
    const isProtein = chain.kind === "Protein";
    const unit = isProtein ? "aa" : "nt";

    grid.appendChild(
      detailBlock(
        isProtein ? "Amino acid sequence" : "Base sequence",
        el("code", "seq", chain.sequence || "—")
      )
    );

    const diBlock = el("div", "detail-block");
    diBlock.appendChild(
      el("div", "detail-label", isProtein ? "Full Cα alphabet" : "Full 3DI sequence")
    );
    diBlock.appendChild(el("code", "seq", chain.three_di || "—"));
    grid.appendChild(diBlock);

    grid.appendChild(
      detailBlock(
        isProtein ? "Amino acid composition" : "Base composition",
        compositionBlock(chain.composition || {}, chain.length, chain.kind)
      )
    );

    const stats = el("div", "detail-block");
    stats.appendChild(el("div", "detail-label", "Trace stats"));
    const pills = el("div", "stat-row");
    pills.appendChild(statPill("Representative atom", chain.atoms_used));
    if (chain.mean_bend_deg !== null && chain.mean_bend_deg !== undefined) {
      pills.appendChild(statPill("Mean bend", `${chain.mean_bend_deg}°`));
    }
    pills.appendChild(statPill("Length", `${chain.length} ${unit}`));
    pills.appendChild(statPill("Chain", chain.chain_id));
    stats.appendChild(pills);
    grid.appendChild(stats);

    const legendBlock = el("div", "detail-block legend-block");
    legendBlock.appendChild(el("div", "detail-label", "Token legend"));
    const legendGrid = el("div", "legend-grid");
    (chain.legend || []).forEach((item) => {
      const row = el("div", "legend-item");
      row.appendChild(tokenChip(item.token, item));
      row.appendChild(el("span", "legend-count", `×${item.count}`));
      row.appendChild(
        el(
          "span",
          "legend-range",
          `c ${item.curvature[0]}…${item.curvature[1]}° · t ${item.twist[0]}…${item.twist[1]}°`
        )
      );
      legendGrid.appendChild(row);
    });
    if (!chain.legend || !chain.legend.length) {
      legendGrid.appendChild(
        el("span", "legend-range", "No complete five-residue windows.")
      );
    }
    legendBlock.appendChild(legendGrid);
    grid.appendChild(legendBlock);

    if (chain.kind === "DNA") {
      const actions = el("div", "detail-actions");
      const button = el(
        "button",
        "small-btn",
        "Transcribe & translate this chain"
      );
      button.type = "button";
      button.addEventListener("click", (event) => {
        event.stopPropagation();
        prefillSequence(chain, structureId);
      });
      actions.appendChild(button);
      actions.appendChild(
        el(
          "p",
          "detail-note",
          "Starts at this fragment's first base in frame +1. Structural " +
            "fragments may not begin at a real start codon, so the peptide " +
            "can be biologically arbitrary."
        )
      );
      grid.appendChild(actions);
    }

    return grid;
  }

  function buildChainRow(chain, structureId) {
    const row = el("tr", "chain-row");
    row.tabIndex = 0;
    row.setAttribute("role", "button");
    row.setAttribute("aria-expanded", "false");

    const typeCell = el("td");
    typeCell.appendChild(tokenStrip(chain));

    const meta = el("div", "chain-meta");
    meta.appendChild(document.createTextNode("dominant"));
    meta.appendChild(tokenChip(chain.dominant_type));
    meta.appendChild(el("span", "", "·"));
    const typeCount = Object.keys(chain.type_counts || {}).length;
    meta.appendChild(
      el(
        "span",
        "",
        `${typeCount} state${typeCount === 1 ? "" : "s"} · ${chain.atoms_used}`
      )
    );
    typeCell.appendChild(meta);

    const lengthCell = el("td", "length-cell");
    lengthCell.appendChild(el("span", "length-num", String(chain.length)));
    lengthCell.appendChild(
      el("span", "unit", chain.kind === "Protein" ? "aa" : "nt")
    );

    const sourceCell = el("td", "source-cell");
    const sourceInner = el("div", "source-inner");
    sourceInner.appendChild(el("strong", "", structureId));
    sourceInner.appendChild(el("span", "chain-label", `chain ${chain.chain_id}`));
    sourceInner.appendChild(
      el("span", `badge ${chain.kind.toLowerCase()}`, chain.kind)
    );
    sourceCell.appendChild(sourceInner);

    row.append(typeCell, lengthCell, sourceCell);

    const detail = el("tr", "detail-row");
    detail.hidden = true;
    const detailCell = el("td");
    detailCell.colSpan = 3;
    detailCell.appendChild(buildDetails(chain, structureId));
    detail.appendChild(detailCell);

    const toggle = () => {
      const open = detail.hidden;
      detail.hidden = !open;
      row.classList.toggle("open", open);
      row.setAttribute("aria-expanded", String(open));
    };
    row.addEventListener("click", toggle);
    row.addEventListener("keydown", (event) => {
      if (event.key === "Enter" || event.key === " ") {
        event.preventDefault();
        toggle();
      }
    });

    return [row, detail];
  }

  function renderSummary(data) {
    const container = $("#summary");
    container.replaceChildren();
    const summary = data.summary;

    const chainParts = [];
    if (summary.dna_chains) chainParts.push(`${summary.dna_chains} DNA`);
    if (summary.rna_chains) chainParts.push(`${summary.rna_chains} RNA`);
    if (summary.protein_chains) chainParts.push(`${summary.protein_chains} protein`);

    const residueParts = [];
    if (summary.nucleic_residues) {
      residueParts.push(`${summary.nucleic_residues} nt`);
    }
    if (summary.protein_residues) {
      residueParts.push(`${summary.protein_residues} aa`);
    }

    const cards = [
      ["Structure", data.structure.id, data.structure.format.toUpperCase(), "mono"],
      [
        "Chains",
        String(summary.chains),
        chainParts.join(" · ") || "none",
      ],
      [
        "Residues",
        String(summary.residues),
        residueParts.join(" · ") || "none",
      ],
      [
        "Structural types",
        `${summary.types_used} / 20`,
        "distinct states across all chains",
      ],
    ];

    cards.forEach(([label, value, sub, className]) => {
      const card = el("div", "summary-card");
      card.appendChild(el("div", "summary-label", label));
      card.appendChild(
        el("div", `summary-value${className ? ` ${className}` : ""}`, value)
      );
      card.appendChild(el("div", "summary-sub", sub));
      container.appendChild(card);
    });
  }

  function render(data) {
    const structureId = data.structure.id;

    $("#structure-title").textContent =
      data.structure.title && data.structure.title !== "Untitled structure"
        ? data.structure.title
        : structureId;
    $("#structure-subtitle").textContent =
      `${structureId} · ${data.structure.format.toUpperCase()} · ` +
      `${data.summary.chains} chain${data.summary.chains === 1 ? "" : "s"} · ` +
      `${data.summary.residues} residues`;

    renderSummary(data);

    tableBody.replaceChildren();
    data.chains.forEach((chain) => {
      const [row, detail] = buildChainRow(chain, structureId);
      tableBody.append(row, detail);
    });

    $("#download-csv").disabled = false;
    results.hidden = false;

    requestAnimationFrame(() => {
      results.scrollIntoView({ behavior: "smooth", block: "start" });
    });
  }

  // --------------------------------------------------------------- status

  function setStatus(message, isError = false) {
    statusNode.textContent = message || "";
    statusNode.classList.toggle("error", Boolean(isError));
  }

  function showError(message) {
    toastNode.textContent = message;
    toastNode.classList.add("show");
    clearTimeout(state.toastTimer);
    state.toastTimer = setTimeout(() => {
      toastNode.classList.remove("show");
    }, 6500);
  }

  function setLoading(loading) {
    document.body.classList.toggle("loading", loading);
    $$("#analyze-form button[type='submit']").forEach((button) => {
      button.disabled = loading;
    });
  }

  function fail(error) {
    const message =
      error && error.message ? error.message : "Something went wrong.";
    setStatus(message, true);
    showError(message);
  }

  // ---------------------------------------------------------------- input

  function setMode(mode) {
    state.mode = mode;
    $$(".tab").forEach((tab) => {
      const active = tab.dataset.mode === mode;
      tab.classList.toggle("active", active);
      tab.setAttribute("aria-selected", String(active));
    });
    $$(".pane").forEach((pane) => {
      pane.classList.toggle("active", pane.dataset.pane === mode);
    });
    setStatus("");
  }

  $$(".tab").forEach((tab) => {
    tab.addEventListener("click", () => setMode(tab.dataset.mode));
  });

  function formatBytes(bytes) {
    if (bytes < 1024) return `${bytes} B`;
    if (bytes < 1024 * 1024) return `${(bytes / 1024).toFixed(1)} KB`;
    return `${(bytes / (1024 * 1024)).toFixed(1)} MB`;
  }

  function setFile(file) {
    if (!file) return;
    if (file.size > MAX_BYTES) {
      showError("That file is larger than the 30 MB limit.");
      return;
    }
    state.file = file;
    fileName.textContent = `${file.name} · ${formatBytes(file.size)}`;
    dropzone.classList.add("has-file");
    setStatus("");
  }

  fileInput.addEventListener("change", () => {
    setFile(fileInput.files && fileInput.files[0]);
  });

  ["dragenter", "dragover"].forEach((eventName) => {
    dropzone.addEventListener(eventName, (event) => {
      event.preventDefault();
      dropzone.classList.add("dragging");
    });
  });

  ["dragleave", "dragend"].forEach((eventName) => {
    dropzone.addEventListener(eventName, () => {
      dropzone.classList.remove("dragging");
    });
  });

  dropzone.addEventListener("drop", (event) => {
    event.preventDefault();
    event.stopPropagation();
    dropzone.classList.remove("dragging");
    setFile(event.dataTransfer.files && event.dataTransfer.files[0]);
  });

  window.addEventListener("dragover", (event) => event.preventDefault());
  window.addEventListener("drop", (event) => event.preventDefault());

  $$(".chip[data-id]").forEach((chip) => {
    chip.addEventListener("click", () => {
      setMode("id");
      pdbInput.value = chip.dataset.id;
      form.requestSubmit();
    });
  });

  $("#use-sample").addEventListener("click", runSample);

  $("#use-example-dna").addEventListener("click", () => {
    setMode("sequence");
    dnaInput.value = EXAMPLE_DNA;
    dnaName.value = "Insulin fragment";
    dnaStrand.value = "coding";
    dnaFrame.value = "1";
    dnaStop.checked = true;
    $("#sequence-caveat").hidden = true;
    runSequence();
  });

  dnaInput.addEventListener("input", () => {
    $("#sequence-caveat").hidden = true;
  });

  privacyAck.addEventListener("change", updatePredictAvailability);
  predictButton.addEventListener("click", predictPeptide);
  $("#download-fasta").addEventListener("click", downloadFasta);
  $("#download-pdb").addEventListener("click", downloadPredictedPdb);

  window.addEventListener("resize", () => {
    if (state.viewer) {
      try {
        state.viewer.resize();
      } catch (error) {
        /* viewer was torn down */
      }
    }
  });

  form.addEventListener("submit", (event) => {
    event.preventDefault();
    if (document.body.classList.contains("loading")) return;

    if (state.mode === "sequence") {
      runSequence();
      return;
    }

    const data = new FormData();
    if (state.mode === "id") {
      const identifier = pdbInput.value.trim();
      if (!identifier) {
        fail(new Error("Enter a PDB identifier such as 1BNA."));
        pdbInput.focus();
        return;
      }
      data.append("pdb_id", identifier);
    } else if (state.mode === "upload") {
      if (!state.file) {
        fail(new Error("Choose a .pdb or .cif file first."));
        return;
      }
      data.append("file", state.file);
    } else {
      const text = pasteInput.value.trim();
      if (!text) {
        fail(new Error("Paste some PDB or mmCIF text first."));
        pasteInput.focus();
        return;
      }
      data.append("text", text);
    }

    const message =
      state.mode === "id"
        ? "Fetching from RCSB and encoding…"
        : "Parsing and encoding…";
    run(data, message);
  });

  async function run(data, message) {
    setLoading(true);
    setStatus(message);
    try {
      const response = await fetch("/api/analyze", {
        method: "POST",
        body: data,
      });
      await handleResponse(response);
    } catch (error) {
      fail(error);
    } finally {
      setLoading(false);
    }
  }

  async function runSample() {
    setLoading(true);
    setStatus("Encoding the bundled 1BNA dodecamer…");
    try {
      const response = await fetch("/api/sample");
      await handleResponse(response);
    } catch (error) {
      fail(error);
    } finally {
      setLoading(false);
    }
  }

  async function readJson(response) {
    const data = await response.json().catch(() => ({}));
    if (!response.ok) {
      let detail = data.detail;
      if (Array.isArray(detail)) {
        detail = detail.map((item) => item.msg || String(item)).join("; ");
      }
      throw new Error(detail || `Request failed (${response.status}).`);
    }
    return data;
  }

  function formatElapsed(milliseconds) {
    if (typeof milliseconds !== "number") return "—";
    return milliseconds >= 1000
      ? `${(milliseconds / 1000).toFixed(2)} s`
      : `${Math.round(milliseconds)} ms`;
  }

  async function handleResponse(response) {
    const data = await readJson(response);

    state.last = data;
    render(data);

    const chainWord = data.summary.chains === 1 ? "chain" : "chains";
    setStatus(
      `Encoded ${data.summary.residues} residues across ` +
        `${data.summary.chains} ${chainWord} in ${formatElapsed(data.elapsed_ms)}.`
    );
  }

  // --------------------------------------------------------------- sequence

  function aaClass(aminoAcid) {
    if (aminoAcid === "*") return "stop";
    if ("DE".includes(aminoAcid)) return "acidic";
    if ("KRH".includes(aminoAcid)) return "basic";
    if ("STNQ".includes(aminoAcid)) return "polar";
    if ("FWY".includes(aminoAcid)) return "aromatic";
    if ("AVILM".includes(aminoAcid)) return "hydrophobic";
    return "special";
  }

  function sequenceBlock(sequence, type) {
    const wrap = el("div", "seq-chain");
    const text = sequence || "";
    if (!text) {
      wrap.appendChild(el("span", "", "—"));
      return wrap;
    }
    if (text.length > 1500) {
      wrap.textContent = text;
      return wrap;
    }
    Array.from(text).forEach((character) => {
      const className =
        type === "protein"
          ? `aa ${aaClass(character)}`
          : `base ${character.toLowerCase()}`;
      wrap.appendChild(el("span", className, character));
    });
    return wrap;
  }

  async function copyText(text) {
    if (navigator.clipboard && window.isSecureContext) {
      await navigator.clipboard.writeText(text);
      return;
    }
    const area = document.createElement("textarea");
    area.value = text;
    area.style.position = "fixed";
    area.style.opacity = "0";
    document.body.appendChild(area);
    area.select();
    document.execCommand("copy");
    area.remove();
  }

  function copyButton(text, label = "Copy sequence") {
    const button = el("button", "copy-btn", label);
    button.type = "button";
    button.addEventListener("click", async () => {
      try {
        await copyText(text);
        button.textContent = "Copied";
        setTimeout(() => {
          button.textContent = label;
        }, 1600);
      } catch (error) {
        showError("Could not copy to the clipboard.");
      }
    });
    return button;
  }

  function sequenceCard({
    title,
    tag,
    sequence,
    lengthLabel,
    className,
    sequenceType = "base",
    chips = [],
  }) {
    const card = el("article", `dogma-card ${className}`);
    const head = el("div", "dogma-card-head");
    const heading = el("div");
    heading.appendChild(el("h3", "", title));
    heading.appendChild(el("span", "dogma-tag", tag));
    head.appendChild(heading);
    head.appendChild(el("span", "dogma-length", lengthLabel));
    card.appendChild(head);
    card.appendChild(sequenceBlock(sequence, sequenceType));

    if (chips.length) {
      const chipWrap = el("div", "dogma-chips");
      chips.forEach((chip) => chipWrap.appendChild(el("span", "dogma-chip", chip)));
      card.appendChild(chipWrap);
    }

    const foot = el("div", "dogma-card-foot");
    foot.appendChild(copyButton(sequence));
    card.appendChild(foot);
    return card;
  }

  function formatSigned(value) {
    const number = Number(value);
    if (!Number.isFinite(number)) return "—";
    return `${number > 0 ? "+" : ""}${number}`;
  }

  function proteinChips(data) {
    const properties = data.properties || {};
    const chips = [];
    if (properties.molecular_weight_da) {
      chips.push(`${(properties.molecular_weight_da / 1000).toFixed(2)} kDa`);
    }
    chips.push(`charge ${formatSigned(properties.net_charge_ph7)}`);
    if (properties.isoelectric_point !== null && properties.isoelectric_point !== undefined) {
      chips.push(`pI ${properties.isoelectric_point}`);
    }
    chips.push(`GRAVY ${properties.gravy}`);
    chips.push(`aromaticity ${properties.aromaticity}`);
    return chips;
  }

  function renderCodons(protein) {
    const list = $("#codon-list");
    list.replaceChildren();
    const codons = protein.codons || [];

    const head = el("div", "codon-row head");
    ["#", "DNA", "mRNA", "amino acid"].forEach((label) =>
      head.appendChild(el("span", "", label))
    );
    list.appendChild(head);

    const limit = 400;
    codons.slice(0, limit).forEach((codon) => {
      let className = "codon-row";
      if (codon.is_start) className += " start";
      if (codon.is_stop) className += " stop";
      const row = el("div", className);
      row.appendChild(el("span", "codon-index", String(codon.position)));
      row.appendChild(el("span", "codon-base", codon.dna));
      row.appendChild(el("span", "codon-base", codon.rna));

      const aminoAcid = el("div", "codon-aa");
      aminoAcid.appendChild(el("strong", "", codon.aa));
      aminoAcid.appendChild(
        el("span", "", AA_NAMES[codon.aa] || "Ambiguous / unknown")
      );
      if (codon.is_start) {
        aminoAcid.appendChild(el("span", "codon-flag", "start"));
      }
      if (codon.is_stop) {
        aminoAcid.appendChild(el("span", "codon-flag", "stop"));
      }
      row.appendChild(aminoAcid);
      list.appendChild(row);
    });

    if (codons.length > limit) {
      list.appendChild(
        el(
          "div",
          "codon-row more",
          `Showing the first ${limit} of ${codons.length} codons.`
        )
      );
    }
    if (!codons.length) {
      list.appendChild(
        el("div", "codon-row more", "No complete codon in this reading frame.")
      );
    }

    $("#codon-hint").textContent =
      `${codons.length} codon${codons.length === 1 ? "" : "s"} · ` +
      "DNA → mRNA → amino acid";
  }

  function renderSequence(data) {
    state.sequence = data;
    state.sequenceRun += 1;
    state.predicting = false;
    state.prediction = null;
    privacyAck.checked = false;

    const name = data.name || "Untitled DNA sequence";
    const strandLabel =
      data.input.strand === "coding" ? "coding strand" : "template strand";
    $("#dogma-title").textContent = name;
    $("#dogma-subtitle").textContent =
      `${data.dna.length} bp · ${data.protein.length} aa · ` +
      `frame +${data.protein.frame} · ${strandLabel}`;

    const cards = $("#dogma-cards");
    cards.replaceChildren();

    const composition = data.dna.composition || {};
    const dnaChips = Object.keys(composition)
      .sort()
      .map((base) => `${base} ${composition[base]}`);

    cards.appendChild(
      sequenceCard({
        title: "DNA",
        tag:
          data.input.strand === "template"
            ? "coding strand (reverse complement)"
            : "coding strand",
        sequence: data.dna.coding,
        lengthLabel: `${data.dna.length} bp`,
        className: "dna",
        chips: dnaChips,
      })
    );
    cards.appendChild(el("div", "dogma-arrow", "→"));
    cards.appendChild(
      sequenceCard({
        title: "mRNA",
        tag: "5′ → 3′ transcript",
        sequence: data.mrna.sequence,
        lengthLabel: `${data.mrna.length} nt`,
        className: "mrna",
      })
    );
    cards.appendChild(el("div", "dogma-arrow", "→"));
    cards.appendChild(
      sequenceCard({
        title: "Peptide",
        tag: "N → C translation",
        sequence: data.protein.sequence,
        lengthLabel: `${data.protein.length} aa`,
        className: "peptide",
        sequenceType: "protein",
        chips: proteinChips(data),
      })
    );

    const warningsNode = $("#dogma-warnings");
    warningsNode.replaceChildren();
    if (data.warnings && data.warnings.length) {
      const notice = el("div", "notice");
      const list = el("ul");
      data.warnings.forEach((warning) =>
        list.appendChild(el("li", "", warning))
      );
      notice.appendChild(list);
      warningsNode.appendChild(notice);
    }

    renderCodons(data.protein);
    resetPrediction();
  }

  function predictionSequence(data) {
    return (data.protein.sequence || "").replace(/\*+$/, "");
  }

  function predictionProblem(data) {
    const sequence = predictionSequence(data);
    if (!sequence) return "There is no peptide sequence to fold.";
    if (sequence.length < 5) {
      return `ESMFold needs at least 5 amino acids; this peptide has ${sequence.length}.`;
    }
    if (sequence.length > MAX_PREDICTION_LENGTH) {
      return (
        `This peptide has ${sequence.length} aa; ESMFold supports up to ` +
        `${MAX_PREDICTION_LENGTH}.`
      );
    }
    if (sequence.includes("*")) {
      return "An internal stop codon breaks the peptide; folding is unavailable.";
    }
    if (!/^[ACDEFGHIKLMNPQRSTVWY]+$/.test(sequence)) {
      return "Ambiguous residues (X) cannot be folded. Use a complete coding sequence.";
    }
    return null;
  }

  function setPredictionStatus(message, isError = false) {
    predictionStatus.textContent = message || "";
    predictionStatus.classList.toggle("error", Boolean(isError));
  }

  function updatePredictAvailability() {
    if (!predictButton) return;
    const problem = state.sequence
      ? predictionProblem(state.sequence)
      : "Convert a DNA sequence first.";
    predictButton.disabled =
      Boolean(problem) || !privacyAck.checked || state.predicting;
    if (!state.sequence) return;

    $("#prediction-copy").textContent =
      problem ||
      `Fold this ${predictionSequence(state.sequence).length} aa peptide with ` +
        "ESMFold v1. The sequence leaves this machine.";
    $("#prediction-badge").textContent = problem ? "Unavailable" : "ESMFold";
  }

  function resetPrediction() {
    state.prediction = null;
    resetViewer();
    $("#viewer-shell").hidden = true;
    setPredictionStatus("");
    predictButton.textContent = "Predict 3D structure";
    updatePredictAvailability();
  }

  async function predictPeptide() {
    if (!state.sequence || state.predicting) return;
    const problem = predictionProblem(state.sequence);
    if (problem) {
      setPredictionStatus(problem, true);
      return;
    }
    if (!privacyAck.checked) {
      setPredictionStatus("Confirm the privacy note before folding.", true);
      return;
    }

    state.predicting = true;
    const version = state.sequenceRun;
    let failed = false;
    updatePredictAvailability();
    predictButton.textContent = "Folding…";
    setPredictionStatus(
      "Running ESMFold. This can take a minute or two…"
    );

    try {
      const response = await fetch("/api/predict", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          sequence: predictionSequence(state.sequence),
          name: state.sequence.name || null,
        }),
      });
      const data = await readJson(response);
      if (version !== state.sequenceRun) return;
      state.prediction = data;
      renderPrediction(data);
    } catch (error) {
      if (version !== state.sequenceRun) return;
      failed = true;
      setPredictionStatus(error.message, true);
    } finally {
      if (version === state.sequenceRun) {
        state.predicting = false;
        updatePredictAvailability();
        predictButton.textContent = state.prediction
          ? "Re-run prediction"
          : "Predict 3D structure";
        if (failed) $("#prediction-badge").textContent = "Failed";
      }
    }
  }

  function renderPrediction(data) {
    const confidence =
      data.mean_plddt !== null && data.mean_plddt !== undefined
        ? ` · mean pLDDT ${data.mean_plddt}`
        : "";
    const cached = data.cached ? " · cached" : "";
    setPredictionStatus(
      `${data.backend} · ${data.length} aa${confidence}${cached} · ` +
        formatElapsed(data.elapsed_ms)
    );
    $("#viewer-meta").textContent = `${data.backend}${confidence}`;
    $("#viewer-shell").hidden = false;
    $("#prediction-badge").textContent = "ESMFold";
    renderViewer(data.pdb);
  }

  function resetViewer() {
    if (state.viewer) {
      try {
        state.viewer.clear();
      } catch (error) {
        /* viewer already removed */
      }
      state.viewer = null;
    }
    const node = $("#viewer");
    if (node) node.replaceChildren();
  }

  function renderViewer(pdb) {
    resetViewer();
    if (!window.$3Dmol) {
      setPredictionStatus(
        "The 3D viewer library did not load. The prediction can still be downloaded.",
        true
      );
      return;
    }

    const node = $("#viewer");
    const viewer = window.$3Dmol.createViewer(node, {
      antialias: true,
    });
    state.viewer = viewer;
    viewer.setBackgroundColor(0xffffff);
    viewer.addModel(pdb, "pdb");
    viewer.setStyle(
      {},
      {
        cartoon: {
          colorfunc: (atom) => {
            const value = typeof atom.b === "number" ? atom.b : 0;
            if (value >= 90) return "#0053d6";
            if (value >= 70) return "#65cbf3";
            if (value >= 50) return "#ffdb13";
            return "#ff7d45";
          },
        },
      }
    );
    viewer.zoomTo();
    viewer.render();
    viewer.resize();
  }

  function slugify(text) {
    return (
      String(text || "sequence")
        .trim()
        .replace(/[^A-Za-z0-9._-]+/g, "-")
        .replace(/^-+|-+$/g, "") || "sequence"
    );
  }

  function downloadFile(filename, text, type) {
    const blob = new Blob([text], { type });
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = filename;
    document.body.appendChild(link);
    link.click();
    link.remove();
    URL.revokeObjectURL(url);
  }

  function wrapSequence(sequence, width = 60) {
    const chunks = [];
    for (let index = 0; index < sequence.length; index += width) {
      chunks.push(sequence.slice(index, index + width));
    }
    return chunks.join("\n");
  }

  function downloadFasta() {
    if (!state.sequence) return;
    const data = state.sequence;
    const name = slugify(data.name || "sequence");
    const text =
      [
        `>${name}_DNA`,
        wrapSequence(data.dna.coding),
        `>${name}_mRNA`,
        wrapSequence(data.mrna.sequence),
        `>${name}_peptide`,
        wrapSequence(data.protein.sequence),
      ].join("\n") + "\n";
    downloadFile(`${name}-central-dogma.fasta`, text, "text/plain");
  }

  function downloadPredictedPdb() {
    if (!state.prediction) return;
    const name = slugify(
      (state.sequence && state.sequence.name) || "peptide"
    );
    downloadFile(`${name}-esmfold.pdb`, state.prediction.pdb, "chemical/x-pdb");
  }

  function prefillSequence(chain, structureId) {
    setMode("sequence");
    dnaInput.value = chain.sequence;
    dnaName.value = `${structureId} chain ${chain.chain_id}`;
    dnaStrand.value = "coding";
    dnaFrame.value = "1";
    dnaStop.checked = true;

    const caveat = $("#sequence-caveat");
    caveat.hidden = false;
    caveat.textContent =
      `Chain ${chain.chain_id} is a structural fragment. The reading frame is ` +
      "arbitrary, so this peptide may not be biologically meaningful.";

    document
      .getElementById("input-panel")
      .scrollIntoView({ behavior: "smooth", block: "start" });
    runSequence();
  }

  async function runSequence() {
    const dna = dnaInput.value.trim();
    if (!dna) {
      fail(new Error("Enter a DNA sequence using A, C, G and T."));
      dnaInput.focus();
      return;
    }

    setLoading(true);
    setStatus("Transcribing and translating…");
    try {
      const response = await fetch("/api/sequence", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          dna,
          strand: dnaStrand.value,
          frame: Number(dnaFrame.value),
          stop_at_stop: dnaStop.checked,
          name: dnaName.value.trim() || null,
        }),
      });
      const data = await readJson(response);
      renderSequence(data);
      dogma.hidden = false;
      requestAnimationFrame(() => {
        dogma.scrollIntoView({ behavior: "smooth", block: "start" });
      });
      setStatus(
        `Converted ${data.dna.length} bp to ${data.protein.length} aa in ` +
          `${formatElapsed(data.elapsed_ms)}.`
      );
    } catch (error) {
      fail(error);
    } finally {
      setLoading(false);
    }
  }

  // ------------------------------------------------------------------ csv

  // ------------------------------------------------------------------ csv

  function csvCell(value) {
    const text = String(value ?? "");
    return /[",\r\n]/.test(text) ? `"${text.replace(/"/g, '""')}"` : text;
  }

  $("#download-csv").addEventListener("click", () => {
    if (!state.last) return;
    const rows = [
      ["kind", "structural type", "length", "source"],
      ...state.last.chains.map((chain) => [
        chain.kind,
        chain.three_di,
        chain.length,
        chain.source,
      ]),
    ];
    const csv = rows.map((row) => row.map(csvCell).join(",")).join("\r\n");
    const blob = new Blob([`\ufeff${csv}`], { type: "text/csv;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = `${state.last.structure.id || "structure"}-3di.csv`;
    document.body.appendChild(link);
    link.click();
    link.remove();
    URL.revokeObjectURL(url);
  });

  $("#download-csv").disabled = true;
})();
