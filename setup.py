from pathlib import Path

from setuptools import setup
from setuptools.command.build_py import build_py


UI_EXAMPLES = (
    "single_input_genes.xlsx",
    "single_input_transcripts.xlsx",
    "single_input_bulk.xlsx",
    "multiple_inputs_1.xlsx",
    "multiple_inputs_2.xlsx",
    "methylation.csv",
    "methylation_for_quantification.csv",
    "miRNA.tsv",
    "miRNA_for_quantification.tsv",
)


class BuildWithUIExamples(build_py):
    def run(self):
        super().run()
        source = Path(__file__).resolve().with_name("examples")
        destination = Path(self.build_lib) / "metaKEGG" / "ui" / "examples"
        self.mkpath(str(destination))
        for name in UI_EXAMPLES:
            self.copy_file(str(source / name), str(destination / name))


if __name__ == "__main__":
    setup(cmdclass={"build_py": BuildWithUIExamples})
