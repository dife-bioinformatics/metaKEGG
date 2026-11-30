from contextlib import contextmanager
from copy import copy
from io import BytesIO
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from xml.etree.ElementTree import ParseError

from Bio.Graphics.KGML_vis import KGMLCanvas
from Bio.KEGG.KGML import KGML_parser
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from ..config import dark_gray, gray, lipid_yellow, white
from ..helpers import helpfunctions as _hf
from ..helpers import kegg_client
from .colorscale import colors_list as metadata_colors


def read_kgml(pathway_id):
    data = kegg_client.fetch(f"{kegg_client.KEGG_GET}/{pathway_id}/kgml", pathway_id, "KGML")
    try:
        return KGML_parser.read(BytesIO(data))
    except (ParseError, ValueError, KeyError) as error:
        raise ValueError(f"KEGG returned invalid KGML for pathway '{pathway_id}': {error}") from error


@contextmanager
def pathway_background(pathway, pathway_id, output_folder):
    """Make the background image local for Biopython and clean it up after drawing."""
    url = pathway.image
    if not url:
        raise ValueError(f"KGML for KEGG pathway '{pathway_id}' has no background image.")
    if not url.startswith(("http://", "https://")):
        if not Path(url).is_file():
            raise ValueError(f"Invalid background image path for KEGG pathway '{pathway_id}': {url}")
        yield
        return
    https_url = url.replace("http://", "https://", 1) if url.startswith("http://") else url
    data = kegg_client.fetch_image(https_url, pathway_id, "map background")
    with TemporaryDirectory(prefix=".background-", dir=output_folder) as directory:
        image_path = Path(directory) / "background.png"
        image_path.write_bytes(data)
        pathway.image = str(image_path)
        try:
            yield
        finally:
            pathway.image = url


def gene_cells(pathway, gene_symbol_KO, rectangles_only=False):
    """Split each original graphic horizontally into its corresponding genes."""
    gene_order = list(gene_symbol_KO)
    positions_by_ko = {}
    for position, gene in enumerate(gene_order):
        for ko in gene_symbol_KO[gene]:
            positions_by_ko.setdefault(ko, []).append(position)

    for entry in pathway.orthologs:
        orthologs = {name.partition(":")[2] for name in entry.name.split()}
        positions = {position for ko in orthologs for position in positions_by_ko.get(ko, ())}
        genes = [gene_order[position] for position in sorted(positions)]

        # Keep the original graphics as a separate list while adding the subcells.
        for graphic in list(entry.graphics):
            graphic.name = ""
            graphic.bgcolor = gray
            if graphic.type == "line" or (rectangles_only and graphic.type != "rectangle"):
                continue
            if not genes:
                continue

            template = copy(graphic)
            width = graphic.width / len(genes)
            left = graphic.x - graphic.width / 2
            for i, gene in enumerate(genes):
                cell = graphic
                if i:
                    cell = copy(template)
                    entry.add_graphics(cell)
                cell.x = left + width * (i + 0.5)
                cell.width = width
                yield entry, cell, gene, genes


def color_transcripts(entry, cell, gene, colors):
    """Split the gene cell vertically, then draw a transparent label over the bands."""
    label = copy(cell)
    label.name = gene
    label.bgcolor = "#ffffff00"
    height = cell.height / len(colors)
    top = cell.y - cell.height / 2
    for i, color in enumerate(colors):
        band = cell
        if i:
            band = copy(cell)
            entry.add_graphics(band)
        band.y = top + height * (i + 0.5)
        band.height = height
        band.bgcolor = color
        band.name = ""
    entry.add_graphics(label)


def input_gene_names(log2fc):
    return {gene.strip().upper(): gene for gene in log2fc}


def expression_colors(path_data, transcripts=False):
    """Prepare the input spelling and colors to use for each gene cell."""
    log2fc = path_data["logFC_dict"]
    secondary = path_data.get("logFC_secondary_dict", {}) if transcripts else {}
    gene_values = list(log2fc.values())
    values = gene_values + [value for group in secondary.values() for value in group]
    cmap, vmin, vmax = _hf.generate_colorscale_map(values)
    norm = mcolors.Normalize(vmin=vmin, vmax=vmax)

    gene_colors = {}
    for gene, color in zip(log2fc, cmap(norm(gene_values))):
        transcript_values = secondary.get(gene, ())
        if len(transcript_values) > 1:
            colors = [tuple(color) for color in cmap(norm(transcript_values))]
        else:
            colors = [tuple(color)]
        gene_colors[gene.strip().upper()] = (gene, colors)
    return gene_colors, (cmap, vmin, vmax)


def highlight_compounds(pathway, compounds_list):
    selected = set(compounds_list)
    for entry in pathway.compounds:
        compound_ids = {name.partition(":")[2] for name in entry.name.split()}
        for graphic in entry.graphics:
            if graphic.name in selected or not compound_ids.isdisjoint(selected):
                graphic.bgcolor = lipid_yellow
                graphic.fgcolor = "#000000"
            else:
                graphic.bgcolor = white
            graphic.name = ""


def save_pathway(pathway, id, pathway_id, output_name, compounds_list, save_to_eps, output_folder, **options):
    highlight_compounds(pathway, compounds_list)
    annotated_map = output_folder / f"{pathway_id}.pdf"
    with pathway_background(pathway, pathway_id, output_folder):
        cnvs = KGMLCanvas(pathway, import_imagemap=True, fontsize=9)
        cnvs.draw(str(annotated_map))
    if save_to_eps:
        copyfile(annotated_map, output_folder / f"{id}_{output_name}_map.pdf")
    _hf.compile_and_write_output_files(
        id=id, pathway_id=pathway_id, output_name=output_name,
        save_to_eps=save_to_eps, output_folder=output_folder, **options)


def draw_expression(parsed_output, info, compounds_list, save_to_eps, output_folder, transcripts=False, bulk=False):
    mapped_pathways = {}
    bulk_colors = None
    if bulk and parsed_output:
        first_pathway = next(iter(parsed_output.values()))
        bulk_colors, (cmap, vmin, vmax) = expression_colors(first_pathway)
        with BytesIO() as pdf, BytesIO() as eps:
            _hf.write_colorbars(pdf, cmap, vmin, vmax, eps_file=eps if save_to_eps else None)
            bulk_colorbars = (pdf.getvalue(), eps.getvalue())

    with (
        pd.ExcelWriter(output_folder / "genes_per_cell.xlsx", engine="xlsxwriter") as writer,
        pd.ExcelWriter(output_folder / "genes_per_cell_input_format.xlsx", engine="xlsxwriter") as writer_input,
    ):
        for counter, (id, path_data) in enumerate(parsed_output.items(), 1):
            print(f'[{counter}/{len(parsed_output)}] {id} ({path_data["name"]})')
            pathway_id = info[id]["corresponding_KO"]
            pathway = read_kgml(pathway_id)
            if bulk_colors is None:
                gene_colors, (cmap, vmin, vmax) = expression_colors(path_data, transcripts)
                colorbar_options = {"cmap": cmap, "vmin": vmin, "vmax": vmax}
            else:
                gene_colors = bulk_colors
                colorbar_options = {"colorbar_pages": bulk_colorbars}

            genes_per_cell = []
            genes_per_cell_input = []
            for entry, cell, gene, group in gene_cells(pathway, info[id]["gene_symbol_KO"], transcripts):
                match = gene_colors.get(gene.strip().upper())
                if match is None:
                    continue
                input_name, colors = match
                if len(colors) > 1:
                    color_transcripts(entry, cell, gene, colors)
                else:
                    cell.name = gene
                    cell.bgcolor = colors[0]
                genes_per_cell.append((gene, group))
                genes_per_cell_input.append((input_name, group))

            _hf.generate_genes_per_cell_spreadsheet(writer, genes_per_cell, id)
            _hf.generate_genes_per_cell_spreadsheet(writer_input, genes_per_cell_input, id)
            mapped_pathways[id] = {"name": path_data["name"], "genes": [gene for gene, _ in genes_per_cell_input]}
            save_pathway(pathway, id, pathway_id, _hf.file_naming_scheme(path_data["name"]), compounds_list,
                         save_to_eps, output_folder, **colorbar_options)
    return mapped_pathways


def draw_KEGG_pathways_genes(parsed_output, info, compounds_list, save_to_eps, output_folder=Path("."), bulk=False):
    return draw_expression(parsed_output, info, compounds_list, save_to_eps, output_folder, bulk=bulk)


def draw_KEGG_pathways_transcripts(parsed_output, info, compounds_list, save_to_eps, output_folder=Path(".")):
    draw_expression(parsed_output, info, compounds_list, save_to_eps, output_folder, transcripts=True)


def intervention_membership(parsed_out_list, intervention_names, colors_list):
    """Find the exact inputs containing each gene for pathways present in every input."""
    if len(set(intervention_names)) != len(intervention_names) or any(
        not name.strip() or "+" in name for name in intervention_names
    ):
        raise ValueError("Input labels must be distinct, nonempty and cannot contain '+'.")
    pathways = [id for id in parsed_out_list[0] if all(id in data for data in parsed_out_list)]
    if not pathways:
        raise ValueError("No pathways are common to all input files.")

    groups = {}
    categories = {(i,) for i in range(len(intervention_names))}
    for id in pathways:
        membership = {}
        for i, dataset in enumerate(parsed_out_list):
            for gene in set(dataset[id]["genes_upper"]):
                membership.setdefault(gene, []).append(i)
        groups[id] = {gene: tuple(indices) for gene, indices in membership.items()}
        categories.update(groups[id].values())

    categories = sorted(categories, key=lambda indices: (len(indices), indices))
    if len(categories) > len(colors_list):
        raise ValueError(f"The pathways need {len(categories)} colors, but only {len(colors_list)} are available.")

    colors = dict(zip(categories, colors_list))
    legend = {"+".join(sorted(intervention_names[i] for i in group)): color for group, color in colors.items()}
    return groups, colors, legend


def draw_multiple_inputs(parsed_out_list, info, groups, colors, legend, compounds_list, save_to_eps, output_folder):
    with pd.ExcelWriter(output_folder / "genes_per_cell.xlsx", engine="xlsxwriter") as writer:
        for counter, (id, membership) in enumerate(groups.items(), 1):
            name = parsed_out_list[0][id]["name"]
            print(f"[{counter}/{len(groups)}] {id} ({name})")
            pathway_id = info[id]["corresponding_KO"]
            pathway = read_kgml(pathway_id)

            genes_per_cell = []
            for _, cell, gene, group in gene_cells(pathway, info[id]["gene_symbol_KO"]):
                category = membership.get(gene.strip().upper())
                if category is not None:
                    cell.bgcolor = colors[category]
                    cell.name = gene
                    genes_per_cell.append((gene, group))

            _hf.generate_genes_per_cell_spreadsheet(writer, genes_per_cell, id)
            save_pathway(pathway, id, pathway_id, _hf.file_naming_scheme(name),
                         compounds_list, save_to_eps, output_folder, color_legend=legend)


def draw_KEGG_pathways_genes_multiple_interventions(parsed_out_list, intervention_names, colors_list,
                                                    compounds_list, save_to_eps, output_folder=Path(".")):
    groups, colors, legend = intervention_membership(parsed_out_list, intervention_names, colors_list)
    info = _hf.collect_pathway_info(groups)
    draw_multiple_inputs(parsed_out_list, info, groups, colors, legend, compounds_list, save_to_eps, output_folder)


async def draw_KEGG_pathways_genes_multiple_interventions_async(parsed_out_list, intervention_names, colors_list,
                                                               compounds_list, save_to_eps, output_folder=Path(".")):
    groups, colors, legend = intervention_membership(parsed_out_list, intervention_names, colors_list)
    if len(groups) > 100:
        raise ValueError(f"A maximum of 100 pathways can be mapped. You requested {len(groups)} pathways.")
    info = await _hf.collect_pathway_info_async(groups)
    draw_multiple_inputs(parsed_out_list, info, groups, colors, legend, compounds_list, save_to_eps, output_folder)


def draw_metadata_presence(parsed_output, info, color_legend, category_for_gene, compounds_list, save_to_eps, output_folder):
    with (
        pd.ExcelWriter(output_folder / "genes_per_cell.xlsx", engine="xlsxwriter") as writer,
        pd.ExcelWriter(output_folder / "genes_per_cell_input_format.xlsx", engine="xlsxwriter") as writer_input,
    ):
        for counter, (id, path_data) in enumerate(parsed_output.items(), 1):
            print(f'[{counter}/{len(parsed_output)}] {id} ({path_data["name"]})')
            pathway_id = info[id]["corresponding_KO"]
            pathway = read_kgml(pathway_id)
            input_names = input_gene_names(path_data["logFC_dict"])

            genes_per_cell = []
            genes_per_cell_input = []
            for _, cell, gene, group in gene_cells(pathway, info[id]["gene_symbol_KO"]):
                key = gene.strip().upper()
                if key in input_names:
                    cell.bgcolor = color_legend[category_for_gene(key)]
                    cell.name = gene
                    genes_per_cell.append((gene, group))
                    genes_per_cell_input.append((input_names[key], group))

            _hf.generate_genes_per_cell_spreadsheet(writer, genes_per_cell, id)
            _hf.generate_genes_per_cell_spreadsheet(writer_input, genes_per_cell_input, id)
            save_pathway(pathway, id, pathway_id, _hf.file_naming_scheme(path_data["name"]),
                         compounds_list, save_to_eps, output_folder, color_legend=color_legend)


def draw_KEGG_pathways_genes_with_methylation(parsed_output, info, genes_from_MM, color_legend,
                                             compounds_list, save_to_eps, output_folder=Path(".")):
    def category_for_gene(gene):
        return "DEG with DMP" if gene in genes_from_MM else "DEG without DMP"

    draw_metadata_presence(parsed_output, info, color_legend, category_for_gene, compounds_list, save_to_eps, output_folder)


def draw_KEGG_pathways_genes_with_miRNA(parsed_output, info, genes_from_miRNA, color_legend,
                                       compounds_list, save_to_eps, output_folder=Path(".")):
    def category_for_gene(gene):
        return "DEmiR target gene" if gene in genes_from_miRNA else "No DEmiR target gene"

    draw_metadata_presence(parsed_output, info, color_legend, category_for_gene, compounds_list, save_to_eps, output_folder)


def draw_KEGG_pathways_genes_with_methylation_and_miRNA(parsed_output, info, genes_from_MM, genes_from_miRNA,
                                                       color_legend, compounds_list, save_to_eps, output_folder=Path(".")):
    def category_for_gene(gene):
        methylation = "DEG with DMP" if gene in genes_from_MM else "DEG without DMP"
        mirna = "DEmiR target gene" if gene in genes_from_miRNA else "no DEmiR target gene"
        return f"{methylation} and {mirna}"

    draw_metadata_presence(parsed_output, info, color_legend, category_for_gene, compounds_list, save_to_eps, output_folder)


def metadata_bins(counts):
    """Build inclusive count labels and one color per bin."""
    maximum = max(counts, default=0)
    edges = [0, 1, 3, 6, 10]
    edges.extend(range(20, min(maximum, 10 * len(metadata_colors)) + 1, 10))
    edges = [edge for edge in edges if edge <= maximum]
    edges = edges[:len(metadata_colors) + 1]
    edges.append(maximum + 1)
    labels = [str(start) if end == start + 1 else f"{start}-{end - 1}"
              for start, end in zip(edges, edges[1:])]
    colors = [dark_gray] + metadata_colors[:len(labels) - 1]
    grouped, _ = np.histogram(counts, bins=edges)
    return edges, labels, colors, grouped


def save_metadata_histograms(path, counts, color_for_count, labels, colors, grouped, title, save_to_eps):
    values, frequencies = np.unique(counts, return_counts=True)
    with PdfPages(path.with_suffix(".pdf")) as pdf:
        for x, y, bar_colors, grouped_plot in (
            (values, frequencies, [color_for_count(value) for value in values], False),
            (labels, grouped, colors, True),
        ):
            fig, ax = plt.subplots()
            try:
                ax.bar(x, y, color=bar_colors, edgecolor="black")
                ax.set_xlabel(f"{title} (grouped)" if grouped_plot else title, fontsize=14)
                ax.set_ylabel("Count", fontsize=14)
                ax.yaxis.set_major_locator(MaxNLocator(integer=True))
                if grouped_plot:
                    ax.tick_params(axis="x", labelrotation=45)
                else:
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                pdf.savefig(fig, bbox_inches="tight", dpi=300)
                if save_to_eps:
                    stem = path.name + ("_grouped" if grouped_plot else "")
                    fig.savefig(path.with_name(f"{stem}.eps"), bbox_inches="tight", dpi=300)
            finally:
                plt.close(fig)


def draw_metadata_counts(parsed_output, info, metadata, compounds_list, save_to_eps, output_folder, workbook, title):
    with (
        pd.ExcelWriter(output_folder / "genes_per_cell.xlsx", engine="xlsxwriter") as writer,
        pd.ExcelWriter(output_folder / "genes_per_cell_input_format.xlsx", engine="xlsxwriter") as writer_input,
        pd.ExcelWriter(output_folder / workbook, engine="xlsxwriter") as writer_metadata,
    ):
        for counter, (id, path_data) in enumerate(parsed_output.items(), 1):
            print(f'[{counter}/{len(parsed_output)}] {id} ({path_data["name"]})')
            pathway_id = info[id]["corresponding_KO"]
            pathway = read_kgml(pathway_id)
            input_names = input_gene_names(path_data["logFC_dict"])

            counts = {key: len(metadata.get(key, [])) for key in input_names}
            edges, labels, colors, grouped = metadata_bins(list(counts.values()))
            norm = mcolors.BoundaryNorm(edges, len(colors))
            cmap = mcolors.ListedColormap(colors)

            def color_for_count(count):
                return colors[norm(count)]

            genes_per_cell = []
            genes_per_cell_input = []
            for _, cell, gene, group in gene_cells(pathway, info[id]["gene_symbol_KO"]):
                key = gene.strip().upper()
                if key in counts:
                    cell.bgcolor = color_for_count(counts[key])
                    cell.name = gene
                    genes_per_cell.append((gene, group))
                    genes_per_cell_input.append((input_names[key], group))

            save_metadata_histograms(output_folder / f"{id}_per_gene_hist", list(counts.values()),
                                     color_for_count, labels, colors, grouped, title, save_to_eps)
            _hf.generate_genes_per_cell_spreadsheet(writer, genes_per_cell, id)
            _hf.generate_genes_per_cell_spreadsheet(writer_input, genes_per_cell_input, id)
            _hf.generate_metadata_per_gene_spreadsheet(writer_metadata, metadata, input_names.values(), id)
            save_pathway(pathway, id, pathway_id, _hf.file_naming_scheme(path_data["name"]),
                         compounds_list, save_to_eps, output_folder, cmap=cmap, cmap_label=title,
                         with_dist_plot=True, bin_labels=labels)


def draw_KEGG_pathways_genes_with_methylation_quantification(parsed_output, info, metadata, compounds_list,
                                                            save_to_eps, output_folder=Path(".")):
    draw_metadata_counts(parsed_output, info, metadata, compounds_list, save_to_eps, output_folder,
                         "cgs_per_gene.xlsx", "DMPs per DEG")


def draw_KEGG_pathways_genes_with_miRNA_quantification(parsed_output, info, metadata, compounds_list,
                                                      save_to_eps, output_folder=Path(".")):
    draw_metadata_counts(parsed_output, info, metadata, compounds_list, save_to_eps, output_folder,
                         "miRNAs_per_gene.xlsx", "DEmiRs per target gene")
