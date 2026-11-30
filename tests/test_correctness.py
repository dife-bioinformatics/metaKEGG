import asyncio
from io import StringIO
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import Mock

from Bio.KEGG.KGML import KGML_parser
import pandas as pd
import pytest
from requests import Response, Timeout

from src.metaKEGG import Pipeline, PipelineAsync
from src.metaKEGG.helpers import helpfunctions as hf
from src.metaKEGG.helpers import kegg_client
from src.metaKEGG.modules import drawing_functions as df
from src.metaKEGG.modules.colorscale import colors_list


def write_workbook(path, genes, bulk=False, terms=None, count=2, pvalue=0.01):
    pathways = {"Term": terms or ["mmu04932:Example: pathway"]}
    if not bulk:
        pathways.update(Category="KEGG_PATHWAY", Count=count, PValue=pvalue,
                        Benjamini=0.02, Genes="ExampleA,ExampleB")
    with pd.ExcelWriter(path) as writer:
        pd.DataFrame(pathways).to_excel(writer, sheet_name="pathways", index=False)
        pd.DataFrame(genes, columns=["gene_symbol", "logFC"]).to_excel(
            writer, sheet_name="gene_metrics", index=False)


def test_failed_render_preserves_working_directory(tmp_path, monkeypatch):
    output = tmp_path / "output"
    cwd = Path.cwd()

    def fail_during_render(*args, output_folder, **kwargs):
        (output_folder / "partial.pdf").touch()
        raise RuntimeError("Rendering failed")

    monkeypatch.setattr(df, "draw_KEGG_pathways_genes", fail_during_render)
    with pytest.raises(RuntimeError, match="Rendering failed"):
        Pipeline("../examples/single_input_genes.xlsx", output_folder_name=output).gene_expression()
    assert Path.cwd() == cwd
    assert not output.exists()
    assert not list(tmp_path.glob(".metakegg-*"))


def test_existing_results_are_preserved(tmp_path, monkeypatch):
    output = tmp_path / "output"
    output.mkdir()
    existing_result = output / "previous.pdf"
    existing_result.write_text("previous results")
    fetch = Mock(side_effect=AssertionError("An occupied output folder should block downloads"))
    monkeypatch.setattr(kegg_client, "fetch", fetch)

    with pytest.raises(FileExistsError, match="already in use"):
        Pipeline("../examples/single_input_genes.xlsx", output_folder_name=output).gene_expression()
    assert existing_result.read_text() == "previous results"
    fetch.assert_not_called()


@pytest.mark.asyncio
@pytest.mark.parametrize("analysis", ["dmps_per_gene", "demirs_per_gene"])
async def test_filtered_metadata_counts_match_the_ids(analysis, tmp_path):
    workbook = tmp_path / "input.xlsx"
    write_workbook(workbook, [("EXAMPLEA", 1), ("ExampleB", 0)])
    metadata = tmp_path / "metadata.CSV"
    pd.DataFrame([
        (" ExampleA ", "item_a", .01), ("examplea", "item_b", .02),
        ("EXAMPLEA", "item_a", .01), ("ExampleA", "failed", .9),
        ("ExampleB", "failed_b", .9),
    ], columns=["symbol", "id", "pval"]).to_csv(metadata, index=False)

    pipeline = PipelineAsync(workbook, output_folder_name="output")
    if analysis == "dmps_per_gene":
        await pipeline.dmps_per_gene(metadata, "pval", .05, "symbol",
                                     probes_to_cgs=True, methylation_probe_column="id")
        report = "cgs_per_gene.xlsx"
        expected = (1, "item")
    else:
        await pipeline.demirs_per_gene(metadata, "pval", .05, "symbol", miRNA_ID_column="id")
        report = "miRNAs_per_gene.xlsx"
        expected = (2, "item_a, item_b")

    genes = pd.read_excel(tmp_path / "output" / report).set_index("Genes in Dataset")
    assert tuple(genes.loc["EXAMPLEA"]) == expected
    assert genes.loc["ExampleB", "Number of Metadata entries"] == 0


@pytest.mark.skipif(sys.version_info < (3, 13), reason="pypdf is used on Python 3.13 and newer")
@pytest.mark.asyncio
async def test_demirs_histograms_keep_their_pdf_graphics_resources(tmp_path):
    output = tmp_path / "demirs"
    pipeline = PipelineAsync("../examples/single_input_genes.xlsx", output_folder_name=output, save_to_eps=True)
    await pipeline.demirs_per_gene("../examples/miRNA_for_quantification.tsv",
                                   miRNA_pvalue_column="miRNA_pval", miRNA_pvalue_threshold=0.05)

    combined, = (path for path in output.glob("*.pdf") if not path.stem.endswith("_map"))
    histogram_pages = hf.PdfReader(combined).pages[4:]
    assert len(histogram_pages) == 2
    for page in histogram_pages:
        required = {operands[0] for operands, op in page.get_contents().operations if op == b"gs"}
        assert required
        assert required.issubset(page["/Resources"]["/ExtGState"])


def test_kegg_parser_keeps_all_orthologs_and_rejects_a_missing_reference(monkeypatch):
    def records(url, pathway_id, asset):
        if pathway_id == "mmu00002":
            return b"ENTRY       mmu00002\n///"
        return (b"KO_PATHWAY  ko00001\n"
                b"GENE        123 ExampleA; description; more [KO:K00001 K00002] [KO:K00003]\n///")

    monkeypatch.setattr(kegg_client, "fetch", records)
    assert hf.read_pathway_info("mmu00001")["gene_symbol_KO"] == {
        "ExampleA": {"K00001", "K00002", "K00003"},
    }
    with pytest.raises(ValueError, match="mmu00002"):
        hf.collect_pathway_info(["mmu00001", "mmu00002"])


def test_kegg_retries_temporary_errors_and_honors_retry_after(monkeypatch):
    unavailable = Response()
    unavailable.status_code = 503
    unavailable.headers["Retry-After"] = "2"
    unavailable._content_consumed = True
    available = Response()
    available.status_code = 200
    available._content = b"ok"
    available._content_consumed = True
    request = Mock(side_effect=[Timeout("timed out"), unavailable, available])
    sleep = Mock()
    monkeypatch.setattr(kegg_client.requests, "get", request)
    monkeypatch.setattr(kegg_client, "time", SimpleNamespace(sleep=sleep))

    assert kegg_client.fetch(f"{kegg_client.KEGG_GET}/mmu04932", "mmu04932", "pathway record") == b"ok"
    assert [call.kwargs["timeout"] for call in request.call_args_list] == [(5, 30)] * 3
    assert [call.args[0] for call in sleep.call_args_list] == [0.5, 2]


def test_kegg_reports_a_missing_kgml_without_retrying(monkeypatch):
    missing = Response()
    missing.status_code = 404
    missing._content_consumed = True
    request = Mock(return_value=missing)
    monkeypatch.setattr(kegg_client.requests, "get", request)

    with pytest.raises(RuntimeError, match=r"KGML.*ko04932.*404"):
        df.read_kgml("ko04932")
    request.assert_called_once()


def test_background_is_removed_even_if_drawing_fails(tmp_path):
    url = "https://www.kegg.jp/kegg/pathway/ko/ko04932.png"
    pathway = SimpleNamespace(image=url)
    with pytest.raises(RuntimeError, match="draw failed"):
        with df.pathway_background(pathway, "ko04932", tmp_path):
            image = Path(pathway.image)
            assert image.is_file() and image.is_relative_to(tmp_path)
            raise RuntimeError("draw failed")
    assert pathway.image == url
    assert not image.exists()
    assert not list(tmp_path.glob(".background-*"))


@pytest.mark.parametrize(("column", "values"), [("Count", {"count": "two"}), ("PValue", {"pvalue": 1.5})])
def test_invalid_pathway_number_names_the_worksheet_and_row(tmp_path, monkeypatch, column, values):
    workbook = tmp_path / "invalid-pathways.xlsx"
    write_workbook(workbook, [("ExampleA", 1)], **values)
    fetch = Mock(side_effect=AssertionError("Invalid pathway data should block downloads"))
    monkeypatch.setattr(kegg_client, "fetch", fetch)
    with pytest.raises(ValueError, match=fr"invalid-pathways.xlsx.*sheet 'pathways', row 2.*'{column}'"):
        Pipeline(workbook).gene_expression()
    fetch.assert_not_called()


def test_conflicting_bulk_pathways_report_both_rows(tmp_path, monkeypatch):
    workbook = tmp_path / "duplicates.xlsx"
    write_workbook(workbook, [("ExampleA", 1)], bulk=True, terms=["mmu04932:First", "mmu04932:Second"])
    fetch = Mock(side_effect=AssertionError("Conflicting rows should block downloads"))
    monkeypatch.setattr(kegg_client, "fetch", fetch)
    with pytest.raises(ValueError, match=r"row 3.*conflicts.*row 2.*mmu04932"):
        Pipeline(workbook).bulk_rnaseq_mapping()
    fetch.assert_not_called()


def test_exact_intervention_membership():
    inputs = [{"mmu04932": {"genes_upper": genes}}
              for genes in [["X", "Y"], ["X", "Y"], ["X"], ["Y"]]]
    groups, _, legend = df.intervention_membership(inputs, ["A", "B", "C", "D"], colors_list)
    assert groups["mmu04932"] == {"X": (0, 1, 2), "Y": (0, 1, 3)}
    assert "A+B+C" in legend and "A+B+D" in legend
    assert "A+B" not in legend


def test_bulk_report_uses_mapped_genes(tmp_path):
    workbook = tmp_path / "bulk.xlsx"
    write_workbook(workbook, [("EXAMPLEA", 0), ("GeneWithoutKeggEntry", 2)], bulk=True)
    Pipeline(workbook, output_folder_name="output").bulk_rnaseq_mapping()
    genes = pd.read_excel(tmp_path / "output" / "pathways_per_gene.xlsx").set_index("Gene")
    assert genes.loc["EXAMPLEA", "Number of pathways"] == 1
    assert genes.loc["GeneWithoutKeggEntry", "Number of pathways"] == 0


def test_bulk_prepares_one_color_scale_and_exports_it_for_each_pathway(tmp_path, monkeypatch):
    workbook = tmp_path / "bulk.xlsx"
    with pd.ExcelWriter(workbook) as writer:
        pd.DataFrame({"Term": ["mmu04932:First", "mmu04933:Second"]}).to_excel(
            writer, sheet_name="pathways", index=False)
        pd.DataFrame({"gene_symbol": ["EXAMPLEA", "ExampleB"], "logFC": [-1, 2]}).to_excel(
            writer, sheet_name="gene_metrics", index=False)

    prepare_colors = Mock(wraps=df.expression_colors)
    write_colorbars = Mock(wraps=hf.write_colorbars)
    monkeypatch.setattr(df, "expression_colors", prepare_colors)
    monkeypatch.setattr(hf, "write_colorbars", write_colorbars)

    output = tmp_path / "output"
    Pipeline(workbook, output_folder_name=output, save_to_eps=True).bulk_rnaseq_mapping()

    prepare_colors.assert_called_once()
    write_colorbars.assert_called_once()
    first_eps = (output / "mmu04932_First_colorbar.eps").read_bytes()
    assert first_eps.startswith(b"%!PS")
    assert (output / "mmu04933_Second_colorbar.eps").read_bytes() == first_eps
    assert len(hf.PdfReader(output / "mmu04932_First.pdf").pages) == 4
    assert len(hf.PdfReader(output / "mmu04933_Second.pdf").pages) == 4


def test_ortholog_lookup_preserves_gene_order_and_deduplicates_multiple_ko_links():
    pathway = KGML_parser.read(StringIO(
        '<pathway name="path:ko04932" org="ko" number="04932" title="Test">'
        '<entry id="1" name="ko:K00002 ko:K00001" type="ortholog">'
        '<graphics name="" type="rectangle" x="30" y="10" width="30" height="8"/>'
        '</entry></pathway>'
    ))
    mapping = {"First": {"K00001"}, "Second": {"K00001", "K00002"}, "Third": {"K00002"}}
    cells = [(gene, cell.x, cell.width) for _, cell, gene, _ in df.gene_cells(pathway, mapping)]
    assert cells == [("First", 20, 10), ("Second", 30, 10), ("Third", 40, 10)]


def test_transcript_bands_keep_each_original_cell():
    pathway = KGML_parser.read(StringIO(
        '<pathway name="path:ko04932" org="ko" number="04932" title="Test">'
        '<entry id="1" name="ko:K00001" type="ortholog">'
        '<graphics name="" type="rectangle" x="20" y="10" width="20" height="8"/>'
        '<graphics name="" type="rectangle" x="60" y="30" width="20" height="8"/>'
        '</entry></pathway>'
    ))
    for entry, cell, gene, _ in df.gene_cells(pathway, {"Abc": {"K00001"}, "Xyz": {"K00001"}}):
        if gene == "Abc":
            df.color_transcripts(entry, cell, gene, ["#ffffff", "#000000"])
    graphics = pathway.entries[1].graphics
    assert [(cell.x, cell.y, cell.width, cell.height) for cell in graphics if cell.name == "Abc"] == [
        (15, 10, 10, 8), (55, 30, 10, 8),
    ]
    assert {(cell.x, cell.y, cell.height) for cell in graphics if cell.x in {25, 65}} == {
        (25, 10, 8), (65, 30, 8),
    }


def test_cli_dispatches_gene_expression(tmp_path, monkeypatch):
    from src.metaKEGG import cli

    output = tmp_path / "cli"
    monkeypatch.setattr("sys.argv", ["metaKEGG", "--analysis_type", "1",
                                   "--input_file_path", "../examples/single_input_genes.xlsx",
                                   "--output_folder_name", str(output), "--save_to_eps"])
    cli.main()
    assert (output / "genes_per_cell.xlsx").is_file()
    map_pdf, = output.glob("*_map.pdf")
    colorbar, = output.glob("*.eps")
    combined_pdf, = [file for file in output.glob("*.pdf") if file != map_pdf]
    assert colorbar.read_bytes().startswith(b"%!PS")
    assert len(hf.PdfReader(map_pdf).pages) == 1
    assert len(hf.PdfReader(combined_pdf).pages) == 4


@pytest.mark.asyncio
async def test_two_async_runs_keep_their_outputs_separate(tmp_path):
    cwd = Path.cwd()
    first = PipelineAsync("../examples/single_input_genes.xlsx", output_folder_name=tmp_path / "first")
    second = PipelineAsync("../examples/single_input_genes.xlsx", output_folder_name=tmp_path / "second")
    await asyncio.gather(first.gene_expression(), second.gene_expression())

    assert Path.cwd() == cwd
    for folder in ("first", "second"):
        assert (tmp_path / folder / "genes_per_cell.xlsx").is_file()


@pytest.mark.parametrize("values", [[], [0, 0]])
def test_empty_and_zero_scores_have_a_neutral_color(values):
    cmap, vmin, vmax = hf.generate_colorscale_map(values)
    assert vmin < 0 < vmax
    assert cmap((0 - vmin) / (vmax - vmin)) == (1, 1, 1, 1)
