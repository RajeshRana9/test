"""
PRo-EDICTOR  -  Protein 3D structure prediction & analysis (ESMFold + Streamlit)

Developed by Rajesh Rana, Department of Bioinformatics, CPGS, OUAT
"""
import io
import os
import re
import time

import altair as alt
import numpy as np
import pandas as pd
import py3Dmol
import requests
import streamlit as st
import biotite.structure as struc
import biotite.structure.io.pdb as pdb
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import streamlit.components.v1 as components

# --------------------------------------------------------------------------
# Constants
# --------------------------------------------------------------------------
API_URL = "https://biohub.ai/api/v1/fold"   # ESMFold2 (replaced the old ESM Atlas endpoint)
MODELS = ["esmfold2.1-fast"]
MIN_LEN, MAX_LEN = 10, 768          # BioHub fold endpoint accepts up to 768 tokens
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

PROPERTY_GROUPS = {
    "Hydrophobic": "AILMFWYV",
    "Polar": "STNQ",
    "Positive": "KRH",
    "Negative": "DE",
    "Special (C/G/P)": "CGP",
}
AA_TO_GROUP = {aa: g for g, aas in PROPERTY_GROUPS.items() for aa in aas}
GROUP_COLORS = {
    "Hydrophobic": "#F28E2B",
    "Polar": "#59A14F",
    "Positive": "#4E79A7",
    "Negative": "#E15759",
    "Special (C/G/P)": "#B07AA1",
}

# AlphaFold-style pLDDT colours
CONF_COLORS = {
    "Very high (>90)": "#0053D6",
    "High (70-90)": "#65CBF3",
    "Low (50-70)": "#FFDB13",
    "Very low (<50)": "#FF7D45",
}
SSE_COLORS = {"Helix": "#E15759", "Sheet": "#EDC948", "Coil": "#BAB0AC"}
SSE_MAP = {"a": "Helix", "b": "Sheet", "c": "Coil"}

EXAMPLES = {
    "Human insulin precursor": (
        "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQASALSLSSSTSTWPEGLDA"
        "TARAPPALVVTANIGQAGGSSSRQFRQRALGTSDSPVLFIHCPGAAGTAQGLEYRGRRVTTELVWEEVDSSPQPQGSESLP"
        "AQPPAQPAPQPEPQQAREPSPEVSCCGLWPRRPQRSQN"
    ),
    "GFP (avGFP)": (
        "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ"
        "HDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNG"
        "IKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
    ),
    "Ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    "Trp-cage (mini protein)": "NLYIQWLKDGGPSSGRPPPS",
}

# --------------------------------------------------------------------------
# Page setup & session state
# --------------------------------------------------------------------------
st.set_page_config(page_title="PRo-EDICTOR", page_icon="🧬", layout="wide")

st.session_state.setdefault("results", {})          # name -> result dict
st.session_state.setdefault("active_name", None)
st.session_state.setdefault("seq_input", EXAMPLES["Human insulin precursor"])
st.session_state.setdefault("name_input", "Human insulin precursor")
st.session_state.setdefault("token_input", "")
st.session_state.setdefault("acc_input", "P01308")
st.session_state.setdefault("example_choice", "Human insulin precursor")


# --------------------------------------------------------------------------
# Helpers: sequence handling
# --------------------------------------------------------------------------
def parse_sequence(raw: str):
    """Accept plain text or FASTA. Returns (clean_seq, header, problems)."""
    header = None
    lines = []
    for line in raw.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is None:
                header = line[1:].strip()
            continue
        lines.append(line)
    seq = re.sub(r"[\s\d*\-]", "", "".join(lines)).upper()

    problems = []
    if not seq:
        problems.append("Please enter an amino-acid sequence.")
        return seq, header, problems
    bad = sorted(set(seq) - STANDARD_AA)
    if bad:
        problems.append(
            f"Unsupported characters: {', '.join(bad)} (only the 20 standard amino acids are allowed)."
        )
    if len(seq) < MIN_LEN:
        problems.append(f"Sequence too short ({len(seq)} aa). Minimum is {MIN_LEN}.")
    if len(seq) > MAX_LEN:
        problems.append(f"Sequence too long ({len(seq)} aa). The BioHub API accepts up to {MAX_LEN}.")
    return seq, header, problems


def _default_token() -> str:
    """Token from Streamlit secrets or environment (never hard-code it)."""
    try:
        tok = st.secrets.get("BIOHUB_API_TOKEN", "")
    except Exception:
        tok = ""
    return tok or os.environ.get("BIOHUB_API_TOKEN", "")


def load_example():
    choice = st.session_state.example_choice
    if choice in EXAMPLES:
        st.session_state.seq_input = EXAMPLES[choice]
        st.session_state.name_input = choice


# --------------------------------------------------------------------------
# Helpers: prediction & structure analysis
# --------------------------------------------------------------------------
@st.cache_data(show_spinner=False, ttl=60 * 60 * 24)
def fold_sequence(seq: str, model: str, _token: str) -> str:
    """Call the BioHub ESMFold2 API (cached per sequence+model; token not part of the cache key)."""
    last_err = "unknown error"
    for attempt in range(3):
        try:
            r = requests.post(
                API_URL,
                headers={"Authorization": f"Bearer {_token}", "Content-Type": "application/json"},
                json={"model": model, "sequence": seq, "include_pdb": True},
                timeout=300,
            )
            if r.status_code == 200:
                pdb_text = r.json().get("pdb")
                if pdb_text and "ATOM" in pdb_text:
                    return pdb_text
                last_err = "API response did not contain a PDB structure."
                break
            if r.status_code in (401, 403):
                raise RuntimeError("Authentication failed - check your BioHub API token.")
            last_err = f"HTTP {r.status_code}: {r.text[:300]}"
            if r.status_code in (400, 410, 413, 422):    # retrying won't help
                break
        except requests.RequestException as e:
            last_err = str(e)
        except ValueError as e:                          # bad JSON
            last_err = f"Invalid response: {e}"
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(last_err)


AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/"
UNIPROT_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)


@st.cache_data(show_spinner=False, ttl=60 * 60 * 24)
def fetch_alphafold_db(accession: str):
    """Download a pre-computed AlphaFold DB model by UniProt accession (free, no key)."""
    last_err = "unknown error"
    for attempt in range(3):
        try:
            r = requests.get(AFDB_API + accession, timeout=60)
            if r.status_code == 404:
                raise RuntimeError(f"No AlphaFold DB model exists for UniProt ID {accession}.")
            if r.status_code == 200:
                entries = r.json()
                if not entries:
                    raise RuntimeError(f"No AlphaFold DB model exists for UniProt ID {accession}.")
                entry = entries[0]
                p = requests.get(entry["pdbUrl"], timeout=120)
                if p.status_code == 200 and "ATOM" in p.text:
                    meta = {k: entry.get(k) for k in
                            ("entryId", "gene", "uniprotDescription", "organismScientificName", "latestVersion")}
                    return p.text, meta
                last_err = f"Could not download model file (HTTP {p.status_code})."
            else:
                last_err = f"HTTP {r.status_code}: {r.text[:200]}"
        except requests.RequestException as e:
            last_err = str(e)
        except (ValueError, KeyError) as e:
            last_err = f"Unexpected response: {e}"
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(last_err)


def confidence_label(v: float) -> str:
    if v > 90:
        return "Very high (>90)"
    if v > 70:
        return "High (70-90)"
    if v > 50:
        return "Low (50-70)"
    return "Very low (<50)"


def analyze_structure(pdb_str: str, seq: str) -> dict:
    """Parse the predicted PDB and compute per-residue and global metrics."""
    atoms = pdb.PDBFile.read(io.StringIO(pdb_str)).get_structure(
        model=1, extra_fields=["b_factor"]
    )
    atoms = atoms[struc.filter_amino_acids(atoms)]
    ca = atoms[atoms.atom_name == "CA"]

    plddt = ca.b_factor.astype(float)
    if plddt.max() <= 1.0 + 1e-6:        # some ESMFold versions report 0-1
        plddt = plddt * 100.0

    n = len(ca)
    # Backbone dihedrals (radians -> degrees), NaN at termini
    try:
        phi, psi, _ = struc.dihedral_backbone(atoms)
        phi, psi = np.degrees(phi), np.degrees(psi)
    except Exception:
        phi = psi = np.full(n, np.nan)
    # Secondary structure
    try:
        sse = [SSE_MAP.get(s, "Coil") for s in struc.annotate_sse(atoms)]
    except Exception:
        sse = ["Coil"] * n
    if len(phi) != n or len(sse) != n:    # safety against odd PDBs
        phi = psi = np.full(n, np.nan)
        sse = ["Coil"] * n

    resnames = [AA3_TO_1.get(r, "X") for r in ca.res_name]
    residues = pd.DataFrame(
        {
            "Residue": ca.res_id,
            "AA": resnames,
            "pLDDT": np.round(plddt, 2),
            "Confidence": [confidence_label(v) for v in plddt],
            "SSE": sse,
            "Phi": np.round(phi, 1),
            "Psi": np.round(psi, 1),
        }
    )

    coords = ca.coord
    dist = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)

    # Contiguous low-confidence regions (pLDDT < 50, >= 5 residues)
    regions, start = [], None
    for i, v in enumerate(list(plddt) + [100.0]):
        if v < 50 and start is None:
            start = i
        elif v >= 50 and start is not None:
            if i - start >= 5:
                regions.append((int(ca.res_id[start]), int(ca.res_id[i - 1])))
            start = None

    return {
        "residues": residues,
        "dist": dist,
        "rg": float(struc.gyration_radius(atoms)),
        "mean_plddt": float(plddt.mean()),
        "n_atoms": int(atoms.array_length()),
        "n_chains": int(len(set(atoms.chain_id))),
        "low_regions": regions,
    }


def sequence_properties(seq: str) -> dict:
    pa = ProteinAnalysis(seq)
    return {
        "Length (aa)": len(seq),
        "Mol. weight (kDa)": round(pa.molecular_weight() / 1000, 2),
        "Isoelectric point": round(pa.isoelectric_point(), 2),
        "Net charge (pH 7.4)": round(pa.charge_at_pH(7.4), 2),
        "GRAVY": round(pa.gravy(), 3),
        "Instability index": round(pa.instability_index(), 1),
        "Aromaticity": round(pa.aromaticity(), 3),
    }


# --------------------------------------------------------------------------
# Helpers: 3D viewer
# --------------------------------------------------------------------------
def plddt_color(v: float) -> str:
    return CONF_COLORS[confidence_label(v)]


def color_groups(res: pd.DataFrame, mode: str):
    """Return list of (atom-selection, colour-spec) pairs for py3Dmol."""
    if mode == "Rainbow (N→C)":
        return [({}, {"color": "spectrum"})]
    if mode == "By chain":
        return [({}, {"colorscheme": "chain"})]
    if mode == "By amino acid":
        return [({}, {"colorscheme": "amino"})]

    if mode == "pLDDT confidence":
        colors = [plddt_color(v) for v in res["pLDDT"]]
    elif mode == "Secondary structure":
        colors = [SSE_COLORS[s] for s in res["SSE"]]
    else:  # "Residue property"
        colors = [GROUP_COLORS[AA_TO_GROUP.get(a, "Special (C/G/P)")] for a in res["AA"]]

    buckets = {}
    for rid, c in zip(res["Residue"], colors):
        buckets.setdefault(c, []).append(int(rid))
    return [({"resi": ids}, {"color": c}) for c, ids in buckets.items()]


def build_view(pdb_str, res, style, mode, bg, labels, spin, highlight, height):
    view = py3Dmol.view(width=800, height=height)
    view.addModel(pdb_str, "pdb")

    base = {
        "cartoon": {},
        "stick": {"radius": 0.15},
        "sphere": {"scale": 0.3},
        "line": {},
    }
    groups = color_groups(res, mode)

    if style == "surface":
        view.setStyle({"cartoon": {"color": "white", "opacity": 0.4}})
        for sel, spec in groups:
            if spec.get("color") == "spectrum":
                spec = {"colorscheme": {"prop": "resi", "gradient": "sinebow",
                                        "min": int(res["Residue"].min()),
                                        "max": int(res["Residue"].max())}}
            view.addSurface(py3Dmol.VDW, {"opacity": 0.85, **spec}, sel)
    else:
        for sel, spec in groups:
            view.setStyle(sel, {style: {**base[style], **spec}})

    if highlight:
        ids = list(range(highlight[0], highlight[1] + 1))
        view.addStyle({"resi": ids}, {"stick": {"color": "magenta", "radius": 0.25}})
    if labels:
        view.addResLabels({"atom": "CA"}, {"fontSize": 10, "showBackground": False,
                                           "fontColor": "white" if bg == "#000000" else "black"})
    view.setBackgroundColor(bg)
    view.zoomTo({"resi": list(range(highlight[0], highlight[1] + 1))} if highlight else {})
    if spin:
        view.spin(True)
    return view


def show_view(view, height):
    """Render a py3Dmol view without stmol (avoids its ipywidgets dependency)."""
    html = view._make_html()
    if hasattr(st, "iframe"):                       # newer Streamlit
        st.iframe(html, height=height + 10)
    else:                                           # older Streamlit
        components.html(html, height=height + 10, width=820)


def legend_html(mapping: dict) -> str:
    return "<br>".join(
        f"<span style='display:inline-block;width:12px;height:12px;border-radius:2px;"
        f"background:{c};margin-right:6px'></span>{k}"
        for k, c in mapping.items()
    )


# --------------------------------------------------------------------------
# Header
# --------------------------------------------------------------------------
st.markdown(
    """
    <div style="text-align:center;">
      <h1 style="font-family:'Times New Roman',serif;color:purple;margin-bottom:0;">PRo-EDICTOR</h1>
      <p><em>Protein 3D-structure prediction &amp; analysis &middot; developed by</em>
         <strong>Rajesh Rana</strong>
         <em>&middot; Department of Bioinformatics, CPGS, OUAT</em></p>
    </div>
    """,
    unsafe_allow_html=True,
)

# --------------------------------------------------------------------------
# Sidebar: input, prediction, history
# --------------------------------------------------------------------------
def _unique_name(name):
    base, k = name, 2
    while name in st.session_state.results:
        name, k = f"{base} ({k})", k + 1
    return name


def _store(result, name):
    st.session_state.results[name] = result
    st.session_state.active_name = name


with st.sidebar:
    st.title("Input")
    source = st.radio(
        "Structure source",
        ["ESMFold2 (any sequence)", "AlphaFold DB (UniProt ID)"],
        help="ESMFold2 predicts a new structure from any sequence. AlphaFold DB downloads the "
             "pre-computed AlphaFold model of a known UniProt protein (free, instant).",
    )

    if source.startswith("AlphaFold"):
        st.text_input("UniProt accession", key="acc_input", help="e.g. P01308 (insulin), P04637 (p53), P42212 (GFP)")
        acc = st.session_state.acc_input.strip().upper()
        acc_ok = bool(UNIPROT_RE.match(acc))
        if acc and not acc_ok:
            st.error("That doesn't look like a UniProt accession (example: P01308).")
        if st.button("⬇️ Fetch AlphaFold model", type="primary", disabled=not acc_ok):
            try:
                with st.spinner("Downloading from AlphaFold DB…"):
                    pdb_str, meta = fetch_alphafold_db(acc)
                    result = analyze_structure(pdb_str, "")
                    aa_seq = "".join(a for a in result["residues"]["AA"] if a in STANDARD_AA)
                    label = meta.get("gene") or meta.get("uniprotDescription") or acc
                    name = _unique_name(f"{label} ({acc}) - AlphaFold DB")
                    result.update(name=name, seq=aa_seq, pdb=pdb_str, props=sequence_properties(aa_seq))
                _store(result, name)
                st.success(f"Loaded {meta.get('entryId', acc)} (model v{meta.get('latestVersion')}).")
            except Exception as e:
                st.error(f"Could not load AlphaFold model: {e}")
    else:
        st.selectbox(
            "Load example", ["Custom"] + list(EXAMPLES), key="example_choice", on_change=load_example
        )
        st.text_area(
            "Amino-acid sequence (plain or FASTA)", key="seq_input", height=220,
            help=f"{MIN_LEN}-{MAX_LEN} residues, standard 20 amino acids only.",
        )
        st.text_input("Protein name", key="name_input")

        SERVER_TOKEN = _default_token()          # set once by the app owner (secrets / env)
        model = MODELS[0]
        token = SERVER_TOKEN
        if not SERVER_TOKEN:
            # Only shown when the owner has not configured a token (e.g. first local run)
            with st.expander("⚙️ Owner setup: API token", expanded=True):
                st.caption(
                    "Add `BIOHUB_API_TOKEN` to `.streamlit/secrets.toml` (or Streamlit Cloud "
                    "Secrets) once, and this box disappears for everyone."
                )
                token = st.text_input("BioHub API token", type="password", key="token_input").strip()

        seq, header, problems = parse_sequence(st.session_state.seq_input)
        st.caption(f"Cleaned sequence length: **{len(seq)}** aa")
        for p in problems:
            st.error(p)

        if not token:
            st.warning("ESMFold2 is unavailable: no API token is configured. "
                       "You can still use the AlphaFold DB source.")
        if st.button("⏳ Predict structure", type="primary", disabled=bool(problems) or not token):
            name = _unique_name(st.session_state.name_input.strip() or header or "Protein")
            try:
                with st.spinner("Predicting structure with ESMFold2…"):
                    pdb_str = fold_sequence(seq, model, token)
                    result = analyze_structure(pdb_str, seq)
                result.update(name=name, seq=seq, pdb=pdb_str, props=sequence_properties(seq))
                _store(result, name)
                st.success("Prediction complete!")
            except Exception as e:
                st.error(f"Prediction failed: {e}")

    if st.session_state.results:
        st.divider()
        names = list(st.session_state.results)
        idx = names.index(st.session_state.active_name) if st.session_state.active_name in names else 0
        st.session_state.active_name = st.selectbox("Active structure", names, index=idx)
        if st.button("🗑️ Clear all results"):
            st.session_state.results = {}
            st.session_state.active_name = None
            st.rerun()

# --------------------------------------------------------------------------
# Main area
# --------------------------------------------------------------------------
tab_view, tab_analysis, tab_about = st.tabs(["🧬 3D Viewer", "📊 Analysis", "ℹ️ About"])
res = st.session_state.results.get(st.session_state.active_name)

with tab_view:
    if not res:
        st.info("💡 Enter or load a sequence in the sidebar and click **Predict structure**.")
    else:
        df = res["residues"]
        left, right = st.columns([3, 1])

        with right:
            st.subheader("Display")
            style = st.selectbox("Style", ["cartoon", "stick", "sphere", "line", "surface"])
            mode = st.selectbox(
                "Colour by",
                ["pLDDT confidence", "Rainbow (N→C)", "Secondary structure",
                 "Residue property", "By amino acid", "By chain"],
            )
            bg = st.color_picker("Background", "#000000")
            labels = st.checkbox("Residue labels", False)
            spin = st.checkbox("Spin", False)
            use_hl = st.checkbox("Highlight a region", False)
            highlight = None
            if use_hl and len(df) > 1:
                lo, hi = int(df["Residue"].min()), int(df["Residue"].max())
                highlight = st.slider("Residue range", lo, hi, (lo, min(lo + 9, hi)))
            height = st.slider("Viewer height", 300, 800, 520, step=20)

            st.markdown("**Legend**")
            if mode == "pLDDT confidence":
                st.markdown(legend_html(CONF_COLORS), unsafe_allow_html=True)
            elif mode == "Secondary structure":
                st.markdown(legend_html(SSE_COLORS), unsafe_allow_html=True)
            elif mode == "Residue property":
                st.markdown(legend_html(GROUP_COLORS), unsafe_allow_html=True)
            else:
                st.caption("Colour scheme is applied automatically.")

        with left:
            st.subheader(f"🧬 {res['name']}")
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Residues", len(df))
            c2.metric("Mean pLDDT", f"{res['mean_plddt']:.1f}")
            c3.metric("Atoms", f"{res['n_atoms']:,}")
            c4.metric("Rg (Å)", f"{res['rg']:.1f}")
            view = build_view(res["pdb"], df, style, mode, bg, labels, spin, highlight, height)
            show_view(view, height)

            d1, d2 = st.columns(2)
            safe = re.sub(r"[^\w\-]+", "_", res["name"])
            d1.download_button("📥 Download PDB", res["pdb"], f"{safe}.pdb", "chemical/x-pdb")
            d2.download_button("📥 Per-residue CSV", df.to_csv(index=False), f"{safe}_residues.csv", "text/csv")

with tab_analysis:
    if not res:
        st.info("Predict a structure first to see the analysis.")
    else:
        df = res["residues"]

        st.subheader("Sequence & structure summary")
        props = dict(res["props"])
        props["Mean pLDDT"] = round(res["mean_plddt"], 1)
        props["Radius of gyration (Å)"] = round(res["rg"], 1)
        sse_pct = df["SSE"].value_counts(normalize=True) * 100
        for k in SSE_COLORS:
            props[f"{k} (%)"] = round(float(sse_pct.get(k, 0.0)), 1)
        items = list(props.items())
        for row_start in range(0, len(items), 5):
            cols = st.columns(5)
            for col, (k, v) in zip(cols, items[row_start:row_start + 5]):
                col.metric(k, v)
        if res["low_regions"]:
            st.warning(
                "Low-confidence regions (pLDDT < 50, likely disordered): "
                + ", ".join(f"{a}-{b}" for a, b in res["low_regions"])
            )

        st.subheader("Per-residue confidence (pLDDT)")
        conf_scale = alt.Scale(domain=list(CONF_COLORS), range=list(CONF_COLORS.values()))
        st.altair_chart(
            alt.Chart(df).mark_bar().encode(
                x=alt.X("Residue:Q"),
                y=alt.Y("pLDDT:Q", scale=alt.Scale(domain=[0, 100])),
                color=alt.Color("Confidence:N", scale=conf_scale,
                                legend=alt.Legend(orient="bottom", title=None)),
                tooltip=["Residue", "AA", "pLDDT", "SSE"],
            ).properties(height=250),
        )

        a, b = st.columns(2)
        with a:
            st.subheader("Amino-acid composition")
            comp = pd.Series(list(res["seq"])).value_counts(normalize=True).mul(100).round(2)
            comp_df = pd.DataFrame({"AA": comp.index, "Percent": comp.values})
            comp_df["Group"] = comp_df["AA"].map(AA_TO_GROUP)
            st.altair_chart(
                alt.Chart(comp_df).mark_bar().encode(
                    x=alt.X("AA:N", sort="-y"),
                    y="Percent:Q",
                    color=alt.Color("Group:N", scale=alt.Scale(
                        domain=list(GROUP_COLORS), range=list(GROUP_COLORS.values()))),
                    tooltip=["AA", "Percent", "Group"],
                ).properties(height=280),
            )
        with b:
            st.subheader("Residue property distribution")
            grp = comp_df.groupby("Group")["Percent"].sum().reset_index()
            st.altair_chart(
                alt.Chart(grp).mark_bar().encode(
                    x=alt.X("Group:N", sort="-y", title=None),
                    y="Percent:Q",
                    color=alt.Color("Group:N", legend=None, scale=alt.Scale(
                        domain=list(GROUP_COLORS), range=list(GROUP_COLORS.values()))),
                    tooltip=["Group", "Percent"],
                ).properties(height=280),
            )

        c, d = st.columns(2)
        with c:
            st.subheader("Ramachandran plot")
            rama = df.dropna(subset=["Phi", "Psi"])
            st.altair_chart(
                alt.Chart(rama).mark_circle(size=35, opacity=0.7).encode(
                    x=alt.X("Phi:Q", scale=alt.Scale(domain=[-180, 180])),
                    y=alt.Y("Psi:Q", scale=alt.Scale(domain=[-180, 180])),
                    color=alt.Color("SSE:N", scale=alt.Scale(
                        domain=list(SSE_COLORS), range=list(SSE_COLORS.values()))),
                    tooltip=["Residue", "AA", "Phi", "Psi", "SSE"],
                ).properties(height=340),
            )
        with d:
            st.subheader("Cα distance map")
            dist = np.clip(res["dist"], 0, 30)
            img = (255 * (1 - dist / 30)).astype(np.uint8)   # bright = close
            st.image(img, width=380, caption="Bright = residues close in space (0-30 Å). Axes: residue index.")

        st.subheader("Per-residue table")
        st.dataframe(df)

with tab_about:
    st.markdown(
        f"""
**PRo-EDICTOR** predicts protein 3D structures from amino-acid sequences using
[ESMFold](https://docs.biohub.ai/api/protein/models/fold) via the BioHub (ESMFold2) API, which requires a free API token.

**Two sources**
- **ESMFold2** folds any new sequence (needs the owner's API token).
- **AlphaFold DB** downloads the pre-computed [AlphaFold](https://alphafold.ebi.ac.uk) model of a known protein by UniProt accession (free, no key). AlphaFold cannot fold arbitrary new sequences through a public API.

**Notes**
- Sequences of {MIN_LEN}-{MAX_LEN} residues with the 20 standard amino acids are supported.
- The B-factor column of the predicted PDB holds the **pLDDT** confidence score (0-100).
- Secondary structure is assigned from the predicted Cα trace (P-SEA algorithm, via Biotite).
- Results are cached, so re-predicting the same sequence is instant.
- Predictions are models, not experimental structures: treat regions with pLDDT < 50 as unreliable.
"""
    )
