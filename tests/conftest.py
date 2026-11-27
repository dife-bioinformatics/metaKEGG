from io import StringIO
from pathlib import Path
import shutil
from xml.etree.ElementTree import Element, SubElement, tostring

import pandas as pd
from PIL import Image
import pytest
from requests import Response

from src.metaKEGG.helpers import helpfunctions as hf


EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


@pytest.fixture(autouse=True)
def example_directory(tmp_path, monkeypatch):
    examples = tmp_path / "examples"
    examples.mkdir()
    for file in EXAMPLES.iterdir():
        if file.is_file() and file.suffix in {".xlsx", ".csv", ".tsv"}:
            shutil.copyfile(file, examples / file.name)
    work_dir = tmp_path / "tests"
    work_dir.mkdir()
    monkeypatch.chdir(work_dir)


@pytest.fixture(scope="session")
def kegg_responses(tmp_path_factory):
    directory = tmp_path_factory.mktemp("kegg")
    image_path = directory / "map.png"
    Image.new("RGB", (900, 850), "white").save(image_path)
    image = image_path.read_bytes()

    symbols = {}
    for file in sorted(EXAMPLES.glob("*.xlsx")):
        with pd.ExcelFile(file) as book:
            for sheet in book.sheet_names:
                table = book.parse(sheet)
                if "gene_symbol" in table:
                    for gene in table["gene_symbol"].dropna():
                        symbols.setdefault(gene.upper(), gene)
    genes = ["ExampleA", "ExampleB", *symbols.values()]
    kgml = Element("pathway", name="path:ko04932", org="ko", number="04932",
                   title="Offline fixture", image=str(image_path))
    records = ["ENTRY       mmu04932", "KO_PATHWAY  ko04932"]
    for i, gene in enumerate(genes, 1):
        ortholog = f"K{i:05d}"
        records.append(f"{'GENE' if i == 1 else '':12}{i} {gene}; fixture [KO:{ortholog}]")
        entry = SubElement(kgml, "entry", id=str(i), name=f"ko:{ortholog}", type="ortholog")
        SubElement(entry, "graphics", name=gene, type="rectangle", x=str(50 + (i % 10) * 85),
                   y=str(30 + (i // 10) * 15), width="80", height="12",
                   fgcolor="#000000", bgcolor="#ffffff")
    for i, compound in enumerate(("C00031", "C00162"), len(genes) + 1):
        entry = SubElement(kgml, "entry", id=str(i), name=f"cpd:{compound}", type="compound")
        SubElement(entry, "graphics", name=compound, type="circle", x="20", y="20",
                   width="8", height="8", fgcolor="#000000", bgcolor="#ffffff")
    flat_file = "\n".join([*records, "///"])
    kgml_file = tostring(kgml, encoding="unicode")

    def kegg_get(pathway, option=None):
        return StringIO(kgml_file if option == "kgml" else flat_file)

    def get_image(url, timeout):
        assert url.startswith("https://rest.kegg.jp/")
        response = Response()
        response.status_code = 200
        response._content = image
        response._content_consumed = True
        return response

    return kegg_get, get_image


@pytest.fixture(autouse=True)
def offline_kegg(monkeypatch, kegg_responses):
    kegg_get, get_image = kegg_responses
    monkeypatch.setattr(hf.REST, "kegg_get", kegg_get)
    monkeypatch.setattr(hf.requests, "get", get_image)
