import argparse

from .modules.pipeline import Pipeline


def parse_args():
    parser = argparse.ArgumentParser(
        prog="metaKEGG", description="Map gene expression and enrichment results onto KEGG pathways.")
    parser.add_argument("--input_file_path", nargs="+", required=True, help="Input Excel workbook(s)")
    parser.add_argument("--analysis_type", type=int, choices=range(1, 10), required=True,
                        help="Analysis number as listed in the README")
    parser.add_argument("--sheet_name_paths", default="pathways")
    parser.add_argument("--sheet_name_genes", default="gene_metrics")
    parser.add_argument("--genes_column", default="gene_symbol")
    parser.add_argument("--log2fc_column", default="logFC")
    parser.add_argument("--count_threshold", type=int, default=2)
    parser.add_argument("--pathway_pvalue", type=float)
    parser.add_argument("--benjamini_threshold", type=float)
    parser.add_argument("--input_label", nargs="+")
    parser.add_argument("--folder_extension")
    parser.add_argument("--output_folder_name")
    parser.add_argument("--compounds_list", nargs="+")
    parser.add_argument("--save_to_eps", action="store_true",
                        help="Export the standalone map PDF and EPS plots or legends")
    parser.add_argument("--methylation_path")
    parser.add_argument("--methylation_pvalue")
    parser.add_argument("--methylation_genes", default="methylation_gene_symbol")
    parser.add_argument("--methylation_pvalue_thresh", type=float)
    parser.add_argument("--methylation_probe_column", default="CG_ID")
    parser.add_argument("--probes_to_cgs", action="store_true")
    parser.add_argument("--miRNA_path")
    parser.add_argument("--miRNA_pvalue")
    parser.add_argument("--miRNA_genes", default="miRNA_gene_symbol")
    parser.add_argument("--miRNA_pvalue_thresh", type=float)
    parser.add_argument("--miRNA_ID_column", default="miRNA_ID")
    args = parser.parse_args()

    if args.analysis_type == 4:
        if len(args.input_file_path) < 2 or len(args.input_label or []) != len(args.input_file_path):
            parser.error("Analysis 4 requires at least two input files and one label per file.")
    elif len(args.input_file_path) != 1:
        parser.error("This analysis requires a single input file.")

    if args.analysis_type in (5, 6, 9) and args.methylation_path is None:
        parser.error("This analysis requires --methylation_path.")
    if args.analysis_type in (7, 8, 9) and args.miRNA_path is None:
        parser.error("This analysis requires --miRNA_path.")
    return args


def main():
    args = parse_args()
    inputs = args.input_file_path if args.analysis_type == 4 else args.input_file_path[0]
    pipeline = Pipeline(
        input_file_path=inputs,
        sheet_name_paths=args.sheet_name_paths,
        sheet_name_genes=args.sheet_name_genes,
        genes_column=args.genes_column,
        log2fc_column=args.log2fc_column,
        output_folder_name=args.output_folder_name,
        folder_extension=args.folder_extension,
        compounds_list=args.compounds_list,
        save_to_eps=args.save_to_eps,
    )
    methods = {
        1: pipeline.gene_expression,
        2: pipeline.transcript_expression,
        3: pipeline.bulk_rnaseq_mapping,
        4: pipeline.multiple_inputs,
        5: pipeline.methylated_genes,
        6: pipeline.dmps_per_gene,
        7: pipeline.mirna_target_genes,
        8: pipeline.demirs_per_gene,
        9: pipeline.methylated_and_mirna_target_genes,
    }
    options = {}
    if args.analysis_type != 3:
        options.update(count_threshold=args.count_threshold,
                       benjamini_threshold=args.benjamini_threshold,
                       pathway_pvalue_threshold=args.pathway_pvalue)
    if args.analysis_type == 4:
        options.update(input_label=args.input_label)
    if args.analysis_type in (5, 6, 9):
        options.update(methylation_file_path=args.methylation_path,
                       methylation_pvalue_column=args.methylation_pvalue,
                       methylation_genes_column=args.methylation_genes,
                       methylation_pvalue_threshold=args.methylation_pvalue_thresh)
    if args.analysis_type == 6:
        options.update(methylation_probe_column=args.methylation_probe_column,
                       probes_to_cgs=args.probes_to_cgs)
    if args.analysis_type in (7, 8, 9):
        options.update(miRNA_file_path=args.miRNA_path,
                       miRNA_pvalue_column=args.miRNA_pvalue,
                       miRNA_genes_column=args.miRNA_genes,
                       miRNA_pvalue_threshold=args.miRNA_pvalue_thresh)
    if args.analysis_type == 8:
        options.update(miRNA_ID_column=args.miRNA_ID_column)
    methods[args.analysis_type](**options)


if __name__ == "__main__":
    main()
