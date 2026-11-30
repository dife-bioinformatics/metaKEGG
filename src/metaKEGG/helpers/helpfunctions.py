from contextlib import ExitStack, contextmanager
from tempfile import TemporaryDirectory
from reportlab.lib.utils import ImageReader
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib import colormaps
from matplotlib.colors import BoundaryNorm, Normalize
import matplotlib.colors as mcolors
import pandas as pd
import os
from numbers import Integral, Real
from matplotlib.backends.backend_pdf import PdfPages
import PIL.Image
from io import BytesIO
from reportlab.pdfgen import canvas
import asyncio
from matplotlib.patches import Patch
import pathlib
import re
import sys

if sys.version_info >= (3, 13):
    from pypdf import PdfReader, PdfWriter
else:
    from PyPDF2 import PdfReader, PdfWriter

from ..config import csv_suffixes, tsv_suffixes, excel_suffixes
from . import kegg_client

def get_colors_from_colorscale(colorscale_list, how_many=None , skip=None):
    """
    Generate a list of hex color codes from a given colorscale list.

    Parameters:
    - colorscale_list (list): A list of colorscale names or colormaps.
    - how_many (int, optional): The number of colors to generate for each colorscale. If not specified,
      the default behavior is to generate the full range of colors in each colorscale.

    Returns:
    list: A list of hex color codes, representing the colors in the specified colorscales.

    Example:
    >>> colorscales = ['viridis', 'plasma']
    >>> get_colors_from_colorscale(colorscales, how_many=5)
    ['#440154', '#3b528b', '#21918c', '#5ec962', '#fde725', '#0d0887', '#7e03a8', '#cc4778', '#f89540', '#f0f921']
    """
    color_list_out = []
    cmap = None

    for cscale in colorscale_list:
        cmap = colormaps[cscale]
        color_list = [mcolors.to_hex(cmap(i)) for i in range(cmap.N)]
        color_list_out.extend(color_list)

    if skip:
        color_list_out = color_list_out[1::skip]

    if how_many:
        color_list_out = color_list_out[:how_many]

    return color_list_out

def file_naming_scheme(input_data, id=None):
    """
    Generate a truncated and standardized file name based on the provided ID and parsed output.

    Parameters:
    - id (str or int): The identifier used to access information in the parsed output.
    - parsed_output (dict): A dictionary containing parsed information, typically obtained from some data processing.

    Returns:
    str: A truncated and standardized file name based on the specified ID and parsed output.

    Example:
    >>> parsed_data = {mmu04141: {'name': 'Protein processing in endoplasmic reticulum'} , mmu00010: {'name': 'Glycolysis / Gluconeogenesis'}}
    >>> file_naming_scheme('mmu04141', parsed_data)
    'Protein_processing_in_endoplasmic_reticulum'
    
    >>> file_naming_scheme('mmu00010', parsed_data)
    'Glycolisis_Gluconeogenesis'
    """
    char_length = 35

    if isinstance(input_data, dict):
        if id is None:
            raise ValueError("When input_data is a dictionary, a valid 'id' must be provided.")
        pathway_name = input_data[id]['name']
    elif isinstance(input_data, str):
        pathway_name = input_data
    else:
        raise ValueError("Unsupported input type. Use a dictionary or a string.")

    truncated_name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "", pathway_name[:char_length])
    if not truncated_name:
        return "pathway"
        
    if len(pathway_name) > char_length:
        if truncated_name[-1] != ' ':
            truncated_name = ' '.join(truncated_name.split(' ')[:-1])
            truncated_name = truncated_name.replace(' ', '_')
        else:
            truncated_name = truncated_name[:-1]
            truncated_name = truncated_name.replace(' ', '_')
    else:
        truncated_name = truncated_name.replace(' ', '_')

    return truncated_name

def read_pathway_info(pathway_id):
    """Read the reference pathway and all KO links for each gene symbol."""
    data = kegg_client.fetch(f"{kegg_client.KEGG_GET}/{pathway_id}", pathway_id, "pathway record")
    try:
        record = data.decode("utf-8")
    except UnicodeDecodeError as error:
        raise ValueError(f"KEGG returned an invalid pathway record for '{pathway_id}'.") from error

    section = None
    corresponding_KO = None
    gene_symbol_KO = {}
    gene_symbol_kegg_id = {}
    for line in record.splitlines():
        section = line[:12].strip() or section
        value = line[12:].strip()
        if section == "KO_PATHWAY" and value:
            corresponding_KO = value.split()[0]
        elif section == "GENE":
            identifiers, separator, description = value.partition(";")
            parts = identifiers.split()
            if not separator or len(parts) < 2:
                continue
            gene_id, gene_symbol = parts[:2]
            gene_symbol_kegg_id[gene_symbol] = gene_id
            for annotation in re.findall(r"\[KO:([^]]+)\]", description):
                gene_symbol_KO.setdefault(gene_symbol, set()).update(re.findall(r"\bK[0-9]{5}\b", annotation))

    if not corresponding_KO or not re.fullmatch(r"ko[0-9]{5}", corresponding_KO):
        raise ValueError(f"KEGG pathway '{pathway_id}' has no KO reference.")

    return {
        "gene_symbol_KO": gene_symbol_KO,
        "gene_symbols": list(gene_symbol_kegg_id),
        "gene_symbol_kegg_id": gene_symbol_kegg_id,
        "corresponding_KO": corresponding_KO,
    }


def collect_pathway_info(parsed_output):
    return {pathway: read_pathway_info(pathway) for pathway in parsed_output}


async def collect_pathway_info_async(parsed_output):
    pathway_genes = {}
    for pathway in parsed_output:
        pathway_genes[pathway] = await asyncio.to_thread(read_pathway_info, pathway)
    return pathway_genes


def check_output_folder(path):
    """Check that the requested destination is new or empty."""
    path = pathlib.Path(path)
    if path.is_symlink() or (path.exists() and (not path.is_dir() or any(path.iterdir()))):
        raise FileExistsError(f"Output path '{path}' is already in use. Choose a different output folder.")
    return path


@contextmanager
def stage_output_folder(path):
    """Publish a completed run to a new or empty output directory."""
    path = check_output_folder(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with TemporaryDirectory(prefix=".metakegg-", dir=path.parent) as temporary_dir:
        work_folder = pathlib.Path(temporary_dir) / "results"
        work_folder.mkdir()
        yield work_folder

        # rmdir also checks that another run has not filled this folder.
        if path.is_dir():
            path.rmdir()
        work_folder.rename(path)


def write_colorbars(output, cmap, vmin=None, vmax=None, cmap_label=None, bin_labels=None, eps_file=None):
    """Write the vertical and horizontal colorbar pages, with an optional vertical EPS."""
    if bin_labels is None:
        norm = Normalize(vmin=vmin, vmax=vmax)
    else:
        norm = BoundaryNorm(range(len(bin_labels) + 1), cmap.N)
    label = cmap_label or r"$\mathrm{log}_2(\mathrm{FC})$"

    with PdfPages(output) as pdf:
        for orientation, size in (("vertical", (1, 12)), ("horizontal", (12, 1))):
            fig, ax = plt.subplots(figsize=size)
            try:
                colorbar = fig.colorbar(ScalarMappable(cmap=cmap, norm=norm),
                                        cax=ax, orientation=orientation)
                if orientation == "vertical":
                    colorbar.ax.set_ylabel(label, rotation=270, labelpad=20, fontsize=20)
                else:
                    colorbar.ax.set_xlabel(label, labelpad=10, fontsize=20)
                colorbar.ax.tick_params(labelsize=16)
                if bin_labels is not None:
                    colorbar.set_ticks(np.arange(len(bin_labels)) + 0.5, labels=bin_labels)
                    colorbar.ax.tick_params(length=0)
                pdf.savefig(fig, bbox_inches="tight", dpi=300)
                if eps_file is not None and orientation == "vertical":
                    fig.savefig(eps_file, format="eps", bbox_inches="tight", pad_inches=0)
            finally:
                plt.close(fig)


def compile_and_write_output_files(id, pathway_id, output_name, cmap_label=None,
                                   color_legend=None, cmap=None, vmin=None, vmax=None,
                                   save_to_eps=False, with_dist_plot=False, bin_labels=None,
                                   output_folder=pathlib.Path("."), colorbar_pages=None):
    """Combine the rendered map, reference image, legend or colorbars, and optional histograms."""
    if sum(option is not None for option in (color_legend, cmap, colorbar_pages)) != 1:
        raise ValueError("Provide one color legend, colormap, or set of colorbar pages.")

    image_data = kegg_client.fetch_image(f"{kegg_client.KEGG_GET}/{id}/image", id, "reference image")

    map_file = output_folder / f"{pathway_id}.pdf"
    hist_file = output_folder / f"{id}_per_gene_hist.pdf"
    file_stem = output_folder / f"{id}_{output_name}"

    with ExitStack() as resources:
        map_pdf = resources.enter_context(map_file.open("rb"))
        reference_pdf = resources.enter_context(BytesIO())
        legend_pdf = resources.enter_context(BytesIO())

        with PIL.Image.open(BytesIO(image_data)) as image:
            reference_canvas = canvas.Canvas(reference_pdf, pagesize=image.size)
            reference_canvas.drawImage(ImageReader(image), 0, 0)
            reference_canvas.save()

        if color_legend is not None:
            handles = [Patch(color=color, label=label) for label, color in color_legend.items()]
            fig, ax = plt.subplots(figsize=(6, 4), dpi=300)
            try:
                ax.legend(handles=handles, loc="center")
                ax.axis("off")
                fig.savefig(legend_pdf, format="pdf", bbox_inches="tight", pad_inches=0)
                if save_to_eps:
                    fig.savefig(f"{file_stem}_legend.eps", bbox_inches="tight", pad_inches=0)
            finally:
                plt.close(fig)
        elif colorbar_pages is None:
            eps_file = f"{file_stem}_colorbar.eps" if save_to_eps else None
            write_colorbars(legend_pdf, cmap, vmin, vmax, cmap_label, bin_labels, eps_file)
        else:
            colorbar_pdf, colorbar_eps = colorbar_pages
            legend_pdf.write(colorbar_pdf)
            if save_to_eps:
                pathlib.Path(f"{file_stem}_colorbar.eps").write_bytes(colorbar_eps)

        writer = PdfWriter()
        pdf_files = [map_pdf, reference_pdf, legend_pdf]
        if with_dist_plot:
            pdf_files.append(resources.enter_context(hist_file.open("rb")))
        for pdf_file in pdf_files:
            for page in PdfReader(pdf_file).pages:
                writer.add_page(page)
        with open(f"{file_stem}.pdf", "wb") as output_file:
            writer.write(output_file)

    map_file.unlink()
    if with_dist_plot:
        hist_file.unlink()


def read_gene_metrics(filepath, sheet_name, genes_column, log2fc_column):
    """Keep original spellings and group valid scores by case-insensitive gene symbol."""
    table = pd.read_excel(filepath, sheet_name=sheet_name)
    missing = {genes_column, log2fc_column}.difference(table.columns)
    if missing:
        raise ValueError(f"Missing columns in sheet '{sheet_name}': {', '.join(sorted(missing))}.")

    symbols = table[genes_column].dropna().astype(str).str.strip()
    symbols = symbols.loc[symbols != ""]
    scores = numeric_values(table.loc[symbols.index, log2fc_column], filepath, sheet_name)

    metrics = {}
    for gene, score in zip(symbols, scores):
        if pd.notna(score) and np.isfinite(score):
            original, values = metrics.setdefault(gene.upper(), (gene, []))
            values.append(score)
    return metrics, symbols.unique().tolist()


def row_location(filepath, sheet_name, index):
    sheet = f", sheet '{sheet_name}'" if sheet_name is not None else ""
    return f"'{filepath}'{sheet}, row {index + 2}"


def numeric_values(column, filepath, sheet_name=None, probability=False):
    values = pd.to_numeric(column, errors="coerce")
    valid_types = column.map(lambda value: isinstance(value, (str, Real)) and not isinstance(value, (bool, np.bool_)))
    invalid = column.notna() & (~np.isfinite(values) | ~valid_types)
    expected = "a finite number"
    if probability:
        invalid |= column.notna() & ~values.between(0, 1)
        expected = "a number between 0 and 1"
    if invalid.any():
        index = invalid[invalid].index[0]
        location = row_location(filepath, sheet_name, index)
        raise ValueError(f"{location} has {column.loc[index]!r} in '{column.name}'. Expected {expected}.")
    return values


def parse_pathway_term(term, location):
    if not isinstance(term, str):
        raise ValueError(f"{location} has an invalid KEGG pathway term {term!r}.")
    id, _, name = term.partition(":")
    id = id.strip()
    if not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9]{0,7}[0-9]{5}", id):
        raise ValueError(f"{location} has an invalid KEGG pathway identifier '{id}'.")
    return id, name.strip() or id


def duplicate_pathway(pathway_id, values, location, seen):
    if pathway_id in seen:
        previous_values, previous_location = seen[pathway_id]
        if values != previous_values:
            raise ValueError(f"{location} conflicts with {previous_location} for KEGG pathway '{pathway_id}'.")
        return True
    seen[pathway_id] = (values, location)
    return False


def validate_probability_threshold(value, name):
    if value is not None and (isinstance(value, (bool, np.bool_)) or
                              not isinstance(value, Real) or not 0 <= value <= 1):
        raise ValueError(f"{name} must be between 0 and 1.")


def filter_kegg_pathways_genes(filepath, sheet_name_paths, sheet_name_genes, genes_column, log2fc_column,
                              count_threshold, benjamini_threshold, raw_pvalue_threshold,
                              number_interventions=1, name_interventions=None):
    """Read DAVID pathway results and collect the scores for qualifying pathways."""
    if count_threshold is not None and (isinstance(count_threshold, (bool, np.bool_)) or
                                        not isinstance(count_threshold, Integral) or count_threshold < 0):
        raise ValueError("The pathway count threshold must be a nonnegative integer.")
    validate_probability_threshold(benjamini_threshold, "The Benjamini-Hochberg threshold")
    validate_probability_threshold(raw_pvalue_threshold, "The raw pathway p-value threshold")

    table = pd.read_excel(filepath, sheet_name=sheet_name_paths)
    required = {"Category", "Term", "Count", "Genes", "PValue", "Benjamini"}
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"Missing columns in sheet '{sheet_name_paths}': {', '.join(sorted(missing))}.")
    metrics, all_genes = read_gene_metrics(filepath, sheet_name_genes, genes_column, log2fc_column)
    kegg_pathways = table.loc[table["Category"] == "KEGG_PATHWAY"].copy()
    thresholds = {"Count": count_threshold, "PValue": raw_pvalue_threshold, "Benjamini": benjamini_threshold}
    for column, threshold in thresholds.items():
        numbers = numeric_values(kegg_pathways[column], filepath, sheet_name_paths, probability=column != "Count")
        if column == "Count":
            invalid = numbers.notna() & ((numbers < 0) | (numbers % 1 != 0))
            if invalid.any():
                location = row_location(filepath, sheet_name_paths, invalid[invalid].index[0])
                raise ValueError(f"{location} must contain a nonnegative integer in 'Count'.")
        if threshold is not None and numbers.isna().any():
            location = row_location(filepath, sheet_name_paths, numbers[numbers.isna()].index[0])
            raise ValueError(f"{location} is missing '{column}' required by the selected threshold.")
        kegg_pathways[column] = numbers

    print(f"Will use thresholds:\nMinimum number of genes in pathway : {count_threshold} (included)\n"
          f"pathway raw pvalue : {raw_pvalue_threshold}\npathway Benjamini-Hochberg : {benjamini_threshold}\n")

    results = {}
    seen = {}
    for index, row in kegg_pathways.iterrows():
        location = row_location(filepath, sheet_name_paths, index)
        pathway_id, pathway_name = parse_pathway_term(row["Term"], location)
        genes_cell = row["Genes"]
        if pd.notna(genes_cell) and not isinstance(genes_cell, str):
            raise ValueError(f"{location} must contain a comma-separated list in 'Genes'.")
        genes = [gene.strip() for gene in genes_cell.split(",") if gene.strip()] if pd.notna(genes_cell) else []
        identity = (pathway_name, [gene.upper() for gene in genes],
                    *(row[column] if pd.notna(row[column]) else None for column in thresholds))
        if duplicate_pathway(pathway_id, identity, location, seen):
            continue
        if ((count_threshold is not None and not row["Count"] >= count_threshold)
                or (raw_pvalue_threshold is not None and not row["PValue"] <= raw_pvalue_threshold)
                or (benjamini_threshold is not None and not row["Benjamini"] <= benjamini_threshold)):
            print(f"Pathway {pathway_name} did not pass the selected thresholds. Skipping.")
            continue
        genes_upper = identity[1]
        scores = {}
        secondary = {}
        for gene, key in zip(genes, genes_upper):
            if key not in metrics:
                print(f"Warning! Gene {gene} in pathway {pathway_id} has no log2FC value.")
                continue
            original, values = metrics[key]
            scores[original] = max(values, key=abs)
            secondary[original] = values

        results[pathway_id] = {"name": pathway_name, "count": row["Count"], "genes": genes,
                               "genes_upper": genes_upper, "pvalue": row["PValue"],
                               "benjamini": row["Benjamini"], "logFC_dict": scores,
                               "logFC_secondary_dict": secondary, "intervention_number": number_interventions,
                               "intervention_name": name_interventions}
    return results, all_genes


def parse_bulk_kegg_pathway_file(filepath, sheet_name_paths, sheet_name_genes, genes_column, log2fc_column,
                                number_interventions=1, name_interventions=None):
    """Read the selected pathways and the input gene scores for bulk mapping."""
    table = pd.read_excel(filepath, sheet_name=sheet_name_paths)
    if "Term" not in table:
        raise ValueError(f"Column 'Term' not found in sheet '{sheet_name_paths}'.")
    metrics, all_genes = read_gene_metrics(filepath, sheet_name_genes, genes_column, log2fc_column)
    scores = {gene: max(values, key=abs) for gene, values in metrics.values()}

    results = {}
    seen = {}
    for index, term in table["Term"].items():
        location = row_location(filepath, sheet_name_paths, index)
        pathway_id, pathway_name = parse_pathway_term(term, location)
        if duplicate_pathway(pathway_id, pathway_name, location, seen):
            continue
        results[pathway_id] = {"name": pathway_name, "genes": all_genes, "logFC_dict": scores,
                               "intervention_number": number_interventions, "intervention_name": name_interventions}
    return results, all_genes


def generate_colorscale_map(log2fc):
    """Build a scale with white at zero and sensible limits for empty or zero scores."""
    vmin = min(log2fc, default=0)
    vmax = max(log2fc, default=0)
    if vmin == 0 and vmax == 0:
        vmin, vmax = -1, 1
    if vmin >= 0:
        colors = ["#FFFFFF", "#EE0000"]
        vmin = 0
    elif vmax <= 0:
        colors = ["#00AA00", "#FFFFFF"]
        vmax = 0
    else:
        colors = ["#00AA00", "#FFFFFF", "#EE0000"]
        limit = max(-vmin, vmax)
        vmin, vmax = -limit, limit
    return LinearSegmentedColormap.from_list("", colors, N=257), vmin, vmax


def generate_genes_per_cell_spreadsheet(writer, genes_per_cell, id):
    """Group genes by their cell membership, retaining distinct cells for the same gene."""
    groups = {}
    for gene, cell_genes in genes_per_cell:
        key = tuple(sorted(cell_genes))
        groups.setdefault(key, {})[gene] = None

    rows = [(", ".join(genes), ", ".join(cell)) for cell, genes in groups.items()]
    df = pd.DataFrame(rows, columns=["Genes in Dataset", "All Genes in Pathway cell"])
    df.to_excel(writer, sheet_name=id, index=False)


def generate_metadata_per_gene_spreadsheet(writer, metadata, genes, pathway_id):
    """Write the same metadata IDs that were counted for the map and histograms."""
    rows = []
    for gene in genes:
        ids = metadata.get(gene.strip().upper(), [])
        rows.append((gene, len(ids), ", ".join(ids)))
    df = pd.DataFrame(rows, columns=["Genes in Dataset", "Number of Metadata entries", "Metadata per gene"])
    df = df.sort_values(by="Number of Metadata entries", ascending=False, kind="stable")
    df.to_excel(writer, sheet_name=pathway_id, index=False)


def generate_pathways_per_gene_spreadsheet(gene_list, pathway_dict, name_extension=None,
                                          output_folder=pathlib.Path(".")):
    """Write the pathway membership for every gene in the input workbook."""
    filename = f"pathways_per_gene_{name_extension}.xlsx" if name_extension else "pathways_per_gene.xlsx"
    membership = {}
    for id, pathway in pathway_dict.items():
        for gene in {symbol.strip().upper() for symbol in pathway["genes"]}:
            membership.setdefault(gene, []).append((id, pathway["name"]))

    rows = []
    for gene in gene_list:
        pathways = membership.get(gene.strip().upper(), [])
        rows.append((gene, len(pathways), ", ".join(id for id, _ in pathways),
                     ", ".join(name for _, name in pathways)))
    df = pd.DataFrame(rows, columns=["Gene", "Number of pathways", "List of pathways", "Path names"])
    df = df.sort_values(by="Number of pathways", ascending=False, kind="stable")
    with pd.ExcelWriter(output_folder / filename, engine="xlsxwriter") as writer:
        df.to_excel(writer, index=False)


def load_metadata(filepath, genes_column, pval_column=None, threshold=None):
    """Load the metadata and keep the rows selected by the p-value threshold."""
    if not isinstance(filepath, (str, os.PathLike)):
        raise ValueError("Please provide a metadata file path.")

    extension = pathlib.Path(filepath).suffix.lower()
    if extension in csv_suffixes or extension in tsv_suffixes:
        metadata = pd.read_csv(filepath, sep="," if extension in csv_suffixes else "\t")
    elif extension in excel_suffixes:
        metadata = pd.read_excel(filepath)
    else:
        raise ValueError(f"Unsupported metadata file type '{extension}' for '{filepath}'.")

    if genes_column not in metadata.columns:
        raise ValueError(f"Column '{genes_column}' not found in '{filepath}'.")
    if pval_column is not None and pval_column not in metadata.columns:
        raise ValueError(f"Column '{pval_column}' not found in '{filepath}'.")
    if threshold is not None:
        if pval_column is None:
            raise ValueError("Please provide a p-value column when setting a metadata threshold.")
        validate_probability_threshold(threshold, "The metadata p-value threshold")
        pvalues = numeric_values(metadata[pval_column], filepath, probability=True)
        metadata = metadata.loc[pvalues < threshold]

    metadata = metadata.dropna(subset=[genes_column]).copy()
    metadata[genes_column] = metadata[genes_column].astype(str).str.strip().str.upper()
    return metadata.loc[metadata[genes_column] != ""]


def metadata_by_gene(metadata, genes_column, id_column, probes_to_cgs=False):
    """Return the distinct qualifying metadata IDs for each gene."""
    if id_column not in metadata.columns:
        raise ValueError(f"Metadata ID column '{id_column}' was not found.")
    rows = metadata[[genes_column, id_column]].dropna().copy()
    rows[id_column] = rows[id_column].astype(str).str.strip()
    if probes_to_cgs:
        rows[id_column] = rows[id_column].str.split("_", n=1).str[0]
    rows = rows.loc[rows[id_column] != ""].drop_duplicates()
    return rows.groupby(genes_column, sort=False)[id_column].agg(list).to_dict()


