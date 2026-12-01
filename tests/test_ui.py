import asyncio
from inspect import signature
from io import BytesIO
import re
from shutil import copytree
from zipfile import ZipFile

import pytest

pytest.importorskip("fastapi")

from starlette.datastructures import FormData, UploadFile

from src.metaKEGG import PipelineAsync
from src.metaKEGG.ui import server as ui_server
from src.metaKEGG.ui.analyses import describe_analyses
from src.metaKEGG.ui.server import EXAMPLES, prepare_job
from src.metaKEGG.ui.worker import run


@pytest.mark.asyncio
async def test_home_uses_a_new_url_when_the_javascript_changes(tmp_path, monkeypatch):
    httpx = pytest.importorskip("httpx")

    static = tmp_path / "static"
    copytree(ui_server.STATIC, static)
    monkeypatch.setattr(ui_server, "STATIC", static)
    script_url = r'src="(/static/ui\.js\?v=[^"]+)"'

    transport = httpx.ASGITransport(app=ui_server.create_app())
    async with httpx.AsyncClient(transport=transport, base_url="http://localhost") as client:
        original = await client.get("/")
        assert original.headers["Cache-Control"] == "no-cache"
        original_url, = re.findall(script_url, original.text)

        new_script = "// Updated UI"
        (static / "ui.js").write_text(new_script, encoding="utf-8")
        updated = await client.get("/")
        updated_url, = re.findall(script_url, updated.text)
        assert updated_url != original_url
        assert (await client.get(updated_url)).text == new_script


def test_installed_ui_has_examples():
    installed_server = pytest.importorskip("metaKEGG.ui.server")
    analyses = installed_server.describe_analyses(installed_server.EXAMPLES)
    assert len(analyses) == 9
    assert all(analysis["example"] is not None for analysis in analyses.values())


def test_all_example_forms_bind_to_their_pipeline(tmp_path):
    analyses = describe_analyses(EXAMPLES)
    assert len(analyses) == 9
    for name, analysis in analyses.items():
        assert [field["name"] for field in analysis["metabolomics_fields"]] == ["compounds_list"]
        assert [field["name"] for field in analysis["export_fields"]] == ["save_to_eps"]
        example = analysis["example"]
        assert example is not None
        values = [("example", "1")]
        if analysis["multiple"]:
            values.extend(("input_label", f"Input {i}") for i in range(len(example["workbooks"])))

        job = prepare_job(name, analysis, FormData(values), tmp_path / name, EXAMPLES)
        signature(PipelineAsync).bind(output_folder_name="results", **job["pipeline"])
        signature(getattr(PipelineAsync, name)).bind(None, **job["options"])
        if name == "bulk_rnaseq_mapping":
            assert analysis["filter_fields"] == []
        if name == "transcript_expression":
            assert job["pipeline"]["sheet_name_genes"] == "transcript_metrics"


def test_uploaded_workbook_produces_a_results_archive(tmp_path):
    source = EXAMPLES / "single_input_genes.xlsx"
    with source.open("rb") as stream:
        form = FormData([
            ("workbooks", UploadFile(BytesIO(stream.read()), filename=source.name, size=source.stat().st_size)),
            ("compounds_list", "c00031, C00022 g00092\r\n\nα-D-Glucose 6-phosphate\n1,2-Diacyl-sn-glycerol"),
            ("count_threshold", "2"),
        ])
    analysis = describe_analyses(EXAMPLES)["gene_expression"]
    job = prepare_job("gene_expression", analysis, form, tmp_path, EXAMPLES)
    assert job["pipeline"]["compounds_list"] == [
        "C00031", "C00022", "G00092", "α-D-Glucose 6-phosphate", "1,2-Diacyl-sn-glycerol",
    ]

    asyncio.run(run(job))

    with ZipFile(tmp_path / "results.zip") as archive:
        files = archive.namelist()
        assert "genes_per_cell.xlsx" in files
        assert "pathways_per_gene.xlsx" in files
        assert any(name.endswith(".pdf") for name in files)
