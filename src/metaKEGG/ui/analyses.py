from inspect import signature

from .. import PipelineAsync


ANALYSES = {
    "gene_expression": ("Gene expression", "Expression",
                        "Color enriched pathways by the log₂ fold change of each gene."),
    "transcript_expression": ("Transcript expression", "Expression",
                              "Show transcript-level expression in stacked bands inside gene cells."),
    "bulk_rnaseq_mapping": ("Bulk RNA-seq mapping", "Expression",
                            "Map all available gene scores onto a list of selected KEGG pathways."),
    "multiple_inputs": ("Multiple inputs", "Expression",
                        "Compare enrichment workbooks and color genes by their exact input overlap."),
    "methylated_genes": ("Differentially methylated genes", "Methylation & miRNA",
                         "Highlight genes with differentially methylated probes."),
    "dmps_per_gene": ("DMPs per gene", "Methylation & miRNA",
                      "Color genes by the number of qualifying methylation probes or CpG sites."),
    "mirna_target_genes": ("miRNA target genes", "Methylation & miRNA",
                           "Highlight genes targeted by differentially expressed miRNAs."),
    "demirs_per_gene": ("DEmiRs per gene", "Methylation & miRNA",
                        "Color genes by the number of qualifying miRNAs that target them."),
    "methylated_and_mirna_target_genes": ("Methylation and miRNA", "Methylation & miRNA",
                                         "Show both methylation and miRNA target status on the same map."),
}

WORKBOOK_FIELDS = {
    "sheet_name_paths": ("Pathway sheet", "text"),
    "sheet_name_genes": ("Gene or transcript sheet", "text"),
    "genes_column": ("Gene symbol column", "text"),
    "log2fc_column": ("Log₂ fold change column", "text"),
}

METABOLOMICS_FIELDS = {
    "compounds_list": ("Highlight compounds (optional)", "compound_list"),
}

EXPORT_FIELDS = {
    "save_to_eps": ("Export standalone map PDF and EPS plots", "checkbox"),
}

FILTER_FIELDS = {
    "count_threshold": ("Minimum pathway gene count", "integer"),
    "pathway_pvalue_threshold": ("Raw pathway p-value", "probability"),
    "benjamini_threshold": ("Benjamini–Hochberg threshold", "probability"),
}

METADATA = {
    "methylation_file_path": {
        "label": "Methylation",
        "fields": {
            "methylation_genes_column": ("Gene symbol column", "text"),
            "methylation_pvalue_column": ("P-value column", "optional"),
            "methylation_pvalue_threshold": ("P-value cutoff", "probability"),
            "methylation_probe_column": ("Probe ID column", "text"),
            "probes_to_cgs": ("Combine probes at the same CpG site", "checkbox"),
        },
        "example": "methylation.csv",
        "quantification": "methylation_for_quantification.csv",
        "values": {"methylation_pvalue_column": "methylation_pval", "methylation_pvalue_threshold": 0.05},
    },
    "miRNA_file_path": {
        "label": "miRNA",
        "fields": {
            "miRNA_genes_column": ("Target gene column", "text"),
            "miRNA_pvalue_column": ("P-value column", "optional"),
            "miRNA_pvalue_threshold": ("P-value cutoff", "probability"),
            "miRNA_ID_column": ("miRNA ID column", "text"),
        },
        "example": "miRNA.tsv",
        "quantification": "miRNA_for_quantification.tsv",
        "values": {"miRNA_pvalue_column": "miRNA_pval", "miRNA_pvalue_threshold": 0.05},
    },
}


def fields_for(parameters, fields):
    return [{"name": name, "label": label, "kind": kind, "default": parameters[name].default}
            for name, (label, kind) in fields.items() if name in parameters]


def describe_analyses(examples):
    """Build the local form from the real constructor and method defaults."""
    constructor = signature(PipelineAsync).parameters
    analyses = {}
    for name, (label, group, description) in ANALYSES.items():
        parameters = signature(getattr(PipelineAsync, name)).parameters
        multiple = "input_label" in parameters
        workbooks = fields_for(constructor, WORKBOOK_FIELDS)
        example_files = ["single_input_bulk.xlsx"] if name == "bulk_rnaseq_mapping" else ["single_input_genes.xlsx"]
        example_values = {}
        if name == "transcript_expression":
            example_files = ["single_input_transcripts.xlsx"]
            next(field for field in workbooks if field["name"] == "sheet_name_genes")["default"] = "transcript_metrics"
        if multiple:
            example_files += ["multiple_inputs_1.xlsx", "multiple_inputs_2.xlsx"]
        metadata = []
        example_metadata = {}
        for parameter, section in METADATA.items():
            if parameter in parameters:
                fields = fields_for(parameters, section["fields"])
                metadata.append({"name": parameter, "label": section["label"], "fields": fields})
                filename = section["quantification"] if name in {"demirs_per_gene", "dmps_per_gene"} else section["example"]
                example_metadata[parameter] = filename
                example_values.update(section["values"])
        example = None
        if examples and all((examples / filename).is_file()
                            for filename in [*example_files, *example_metadata.values()]):
            example = {"workbooks": example_files, "metadata": example_metadata, "values": example_values}
        analyses[name] = {
            "label": label, "group": group, "description": description, "multiple": multiple,
            "workbook_fields": workbooks, "filter_fields": fields_for(parameters, FILTER_FIELDS),
            "metadata": metadata, "metabolomics_fields": fields_for(constructor, METABOLOMICS_FIELDS),
            "export_fields": fields_for(constructor, EXPORT_FIELDS),
            "example": example,
        }
    return analyses
