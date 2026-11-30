import datetime
from typing import Optional, List, Union
from pathlib import Path
from ..helpers import helpfunctions as _hf
from ..modules import drawing_functions as _df
from ..modules import colorscale as _cs

class PipelineAsync:
    """
    Class for executing different analyses on KEGG pathways with various data inputs.
    """
    def __init__(
        self,
        input_file_path: Union[str, Path, List[str], List[Path]],
        sheet_name_paths: str = "pathways",
        sheet_name_genes: str = "gene_metrics",
        genes_column: str = "gene_symbol",
        log2fc_column: str = "logFC",
        output_folder_name: Optional[str] = None,
        folder_extension: Optional[str] = None,
        compounds_list: Optional[List[str]] = None,
        save_to_eps: bool = False

    ) -> None:
        
        self.input_file_path = input_file_path

        self.sheet_name_paths = sheet_name_paths
        self.sheet_name_genes = sheet_name_genes
        self.genes_column = genes_column
        self.log2fc_column = log2fc_column

        self.compounds_list = compounds_list if compounds_list is not None else []
        self.output_folder_name = output_folder_name
        self.folder_extension = folder_extension
        self.save_to_eps = save_to_eps


    def find_file_folder(self):
        """Return the folder containing the first input workbook."""
        paths = self.input_file_path if isinstance(self.input_file_path, list) else [self.input_file_path]
        if not paths:
            raise ValueError("Please provide at least one input workbook.")
        for path in paths:
            if not Path(path).is_file():
                raise FileNotFoundError(f"The input file '{path}' does not exist.")
        return Path(paths[0]).resolve().parent

    def get_output_folder(self, folder_path, analysis_extension):
        """Build the output path without creating or replacing any files."""
        today = datetime.date.today().strftime("%Y-%m-%d")
        name = self.output_folder_name or f"draw_KEGG_{today}_{analysis_extension}"
        if self.folder_extension is not None:
            name = f"{name}_{self.folder_extension}"
        return _hf.check_output_folder(folder_path / name)

    async def gene_expression(self, benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Perform the Gene expression pipeline.

        Raises:
        TypeError: If the input_file_path is a list, as this analysis expects a single input file.

        Prints:
        - Execution message.
        - Output folder path.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to filter KEGG pathways for genes, parse the input file, and draw KEGG pathways.
        - The output files are located in the created output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'Gene expression')

        print("Executing analysis: Gene expression...\n")
        folder_of_input = self.find_file_folder()

        analysis_extension = 'genes'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')
        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column= self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_genes(parsed_output=parsed_out , info=pathway_info , compounds_list=self.compounds_list ,save_to_eps=self.save_to_eps, output_folder=work_folder)
        print(f'\nDone! \nOutput files are located in {output_folder}')

    async def transcript_expression(self, benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Perform the Transcript expression pipeline.

        Raises:
        TypeError: If the input_file_path is a list, as this analysis expects a single input file.

        Prints:
        - Execution message.
        - Output folder path.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to filter KEGG pathways for genes, parse the input file, and draw KEGG pathways for transcripts.
        - The output files are located in the created output folder.
        """    
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'Transcript expression')
        
        print("Executing analysis: Transcript expression...\n")
        folder_of_input = self.find_file_folder()
        analysis_extension = 'transcripts'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')
        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_transcripts(parsed_output=parsed_out , info=pathway_info , compounds_list=self.compounds_list , save_to_eps=self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')

    async def multiple_inputs(self, input_label: List[str], benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Perform the Multiple Inputs pipeline.

        Raises:
        TypeError: If the input_file_path is not a list, if the input_label is not a list,
                or if the number of input files does not match the number of labels.

        Prints:
        - Execution message.
        - Output folder path.
        - Information about the number of inputs to be mapped.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to filter KEGG pathways for genes, parse input files for multiple interventions,
        and draw KEGG pathways for genes with multiple interventions.
        - The output files are located in the created output folder.
        """
        if not isinstance(self.input_file_path , list):
            raise TypeError('Please provide a list of inputs to perform \'Multiple inputs')
        elif not isinstance(input_label , list):
            raise TypeError('Please provide a list with a label for each input file.')
        elif isinstance(input_label , list) and isinstance(self.input_file_path , list) and (len(self.input_file_path) != len(input_label)):
            raise TypeError('Please make sure that every input file has a corresponding label.')
        print("Executing analysis : Multiple inputs...\n")
        
        how_many =  len(input_label)
        analysis_extension = f'{how_many}_inputs'
        
        if how_many < 2:
            raise ValueError("Please provide at least two input files for this analysis.")
        folder_of_input = self.find_file_folder()
        output_folder = self.get_output_folder(folder_of_input, analysis_extension)
        print(f'Output folder is {output_folder}\n')
        print(f"You want to map {how_many} inputs in total.")

        parsed_out_list = []
        all_genes_list = []
        print('Parsing input file...\n')
        for file_counter, (file, label) in enumerate(zip(self.input_file_path, input_label), 1):
            print(f"File {file_counter}: {file}, label {label}\n")
            parsed_out, all_genes = _hf.filter_kegg_pathways_genes(
                filepath=file, sheet_name_paths=self.sheet_name_paths, sheet_name_genes=self.sheet_name_genes,
                genes_column=self.genes_column, log2fc_column=self.log2fc_column, count_threshold=count_threshold,
                benjamini_threshold=benjamini_threshold, raw_pvalue_threshold=pathway_pvalue_threshold,
                number_interventions=file_counter, name_interventions=label)
            if not parsed_out:
                raise ValueError(f"Input '{label}' has no pathways with the selected settings.")
            parsed_out_list.append(parsed_out)
            all_genes_list.append(all_genes)
        print('Finished parsing input file\n')

        with _hf.stage_output_folder(output_folder) as work_folder:
            for list_counter , (parsed_out_i, all_genes_i) in enumerate(zip(parsed_out_list , all_genes_list)):
                _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes_i, pathway_dict=parsed_out_i , name_extension="input"+str(list_counter+1), output_folder=work_folder)

            print('Collecting pathway info & mapping pathways...\n')
            await _df.draw_KEGG_pathways_genes_multiple_interventions_async(parsed_out_list=parsed_out_list , intervention_names=input_label , colors_list=_cs.colors_list , compounds_list=self.compounds_list , save_to_eps=self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}\n')

    async def methylated_genes(self, methylation_file_path: Union[str, Path], methylation_pvalue_column: Optional[str] = None, methylation_pvalue_threshold: Optional[float] = None, methylation_genes_column: str = "methylation_gene_symbol",
                                      benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Perform the Methylated genes pipeline.

        Raises:
        TypeError: If the input_file_path is a list.

        ValueError: If the methylation file path is not provided or is invalid, or if there are no genes with a methylation profile.

        Prints:
        - Execution message.
        - Output folder path.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to load and evaluate methylation metadata, filter KEGG pathways for genes with methylation,
        and draw KEGG pathways for genes with methylation.
        - The output files are located in the created output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'Methylated genes')
        
        print("Executing analysis : Methylated genes...\n")

        folder_of_input = self.find_file_folder()
        analysis_extension = 'methylation'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')
        
        methylation_df = _hf.load_metadata(methylation_file_path, methylation_genes_column,
                                           methylation_pvalue_column, methylation_pvalue_threshold)
        genes_from_MM = set(methylation_df[methylation_genes_column])
        if not genes_from_MM:
            raise ValueError("There are no genes with a methylation profile.")
        
        methylation_options = ['DEG with DMP' , 'DEG without DMP']
        color_to_methylation = { meth : color for (meth , color) in zip(methylation_options , _cs.colors_list)}
        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_genes_with_methylation(parsed_output=parsed_out , info=pathway_info , genes_from_MM=genes_from_MM , color_legend=color_to_methylation , compounds_list=self.compounds_list , save_to_eps=self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')

    async def mirna_target_genes(self, miRNA_file_path: Union[str, Path] = None, miRNA_pvalue_column: Optional[str] = None, miRNA_pvalue_threshold: Optional[float] = None, miRNA_genes_column: str = "miRNA_gene_symbol", 
                                benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Perform the miRNA target genes pipeline.

        Raises:
        TypeError: If the input_file_path is a list.

        ValueError: If the miRNA file path is not provided or is invalid, or if there are no genes with a miRNA profile.

        Prints:
        - Execution message.
        - Output folder path.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to load and evaluate miRNA metadata, filter KEGG pathways for genes with miRNA,
        and draw KEGG pathways for genes with miRNA.
        - The output files are located in the created output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'miRNA target genes')
        
        print("Executing analysis : miRNA target genes...\n")

        folder_of_input = self.find_file_folder()    
        analysis_extension = 'miRNA'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')

        miRNA_df = _hf.load_metadata(miRNA_file_path, miRNA_genes_column,
                                           miRNA_pvalue_column, miRNA_pvalue_threshold)
        genes_from_miRNA = set(miRNA_df[miRNA_genes_column])
        if not genes_from_miRNA:
            raise ValueError("There are no genes with a miRNA profile.")

        miRNA_options = ['DEmiR target gene' , 'No DEmiR target gene']
        color_to_miRNA = {miRNA : color for (miRNA , color) in zip(miRNA_options , _cs.colors_list)}
        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")        
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_genes_with_miRNA(parsed_output=parsed_out , info=pathway_info , genes_from_miRNA=genes_from_miRNA , color_legend=color_to_miRNA , compounds_list=self.compounds_list , save_to_eps=self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')

    async def methylated_and_mirna_target_genes(self, methylation_file_path: Union[str, Path], methylation_pvalue_column: Optional[str] = None, methylation_pvalue_threshold: Optional[float] = None, methylation_genes_column: str = "methylation_gene_symbol",
                                                miRNA_file_path: Union[str, Path] = None, miRNA_pvalue_column: Optional[str] = None, miRNA_pvalue_threshold: Optional[float] = None, miRNA_genes_column: str = "miRNA_gene_symbol",
                                                benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Performs the Methylated + miRNA target genes pipeline.

        Raises:
            TypeError: If input_file_path is a list.
            ValueError: If there are issues with loading methylation or miRNA metadata.
                        If invalid values are provided for pvalue_thresh.
            KeyError: If a specified column is not found in the metadata dataframe.

        Prints:
            Execution message.
            Output folder location.

        Returns:
            None. Results are saved in the output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'Methylated + miRNA target genes')
        
        print("Executing analysis : Methylated + miRNA target genes...\n")

        folder_of_input = self.find_file_folder()    
        analysis_extension = 'methylation_and_miRNA'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')

        methylation_df = _hf.load_metadata(methylation_file_path, methylation_genes_column,
                                           methylation_pvalue_column, methylation_pvalue_threshold)
        genes_from_MM = set(methylation_df[methylation_genes_column])
        if not genes_from_MM:
            raise ValueError("There are no genes with a methylation profile.")


        miRNA_df = _hf.load_metadata(miRNA_file_path, miRNA_genes_column,
                                           miRNA_pvalue_column, miRNA_pvalue_threshold)
        genes_from_miRNA = set(miRNA_df[miRNA_genes_column])
        if not genes_from_miRNA:
            raise ValueError("There are no genes with a miRNA profile.")
        

        methylation_w_miRNA_options = ['DEG with DMP and DEmiR target gene', 'DEG without DMP and DEmiR target gene',
                                       'DEG with DMP and no DEmiR target gene', 'DEG without DMP and no DEmiR target gene']
        color_to_methylation_w_miRNA = { meth_miRNA : color for (meth_miRNA , color) in zip(methylation_w_miRNA_options , _cs.colors_list)}
        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")        
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_genes_with_methylation_and_miRNA(parsed_output=parsed_out , info=pathway_info ,
                                                                    genes_from_MM=genes_from_MM , genes_from_miRNA=genes_from_miRNA,
                                                                    color_legend=color_to_methylation_w_miRNA , compounds_list=self.compounds_list , save_to_eps=self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')

    async def bulk_rnaseq_mapping(self):
        """
        Perform a single input analysis with bulk mapping for genes.

        Raises:
            TypeError: If input_file_path is a list.

        Prints:
            Execution message.
            Output folder location.

        Returns:
            None. Results are saved in the output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'Bulk RNAseq mapping')

        print("Executing analysis : Bulk RNAseq mapping...\n")

        folder_of_input = self.find_file_folder()    
        analysis_extension = 'bulk'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}')
        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.parse_bulk_kegg_pathway_file(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")        
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            print('Mapping pathways...\n')
            mapped_pathways = _df.draw_KEGG_pathways_genes(
                parsed_out, pathway_info, self.compounds_list, self.save_to_eps, output_folder=work_folder, bulk=True)
            _hf.generate_pathways_per_gene_spreadsheet(all_genes, mapped_pathways, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')

    async def demirs_per_gene(self, miRNA_file_path: Union[str, Path] = None, miRNA_pvalue_column: Optional[str] = None, miRNA_pvalue_threshold: Optional[float] = None, miRNA_genes_column: str = "miRNA_gene_symbol", miRNA_ID_column: str = "miRNA_ID",
                                               benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Performs the DEmiRs per gene pipeline.

        Raises:
        TypeError: If the input_file_path is a list.

        ValueError: If the miRNA file path is not provided or is invalid, or if there are no genes with a miRNA profile.

        Prints:
        - Execution message.
        - Output folder path.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to load and evaluate miRNA metadata, filter KEGG pathways for genes with miRNA,
        and draw KEGG pathways for genes with miRNA.
        - The output files are located in the created output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'DEmiRs per gene')
        
        print("Executing analysis : DEmiRs per gene...\n")

        folder_of_input = self.find_file_folder()    
        analysis_extension = 'miRNA_quantification'
        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')

        miRNA_df = _hf.load_metadata(miRNA_file_path, miRNA_genes_column,
                                           miRNA_pvalue_column, miRNA_pvalue_threshold)
        if miRNA_df.empty:
            raise ValueError("There are no genes with a miRNA profile.")

        metadata = _hf.metadata_by_gene(miRNA_df, miRNA_genes_column, miRNA_ID_column)

        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")        
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_genes_with_miRNA_quantification(
                parsed_out, pathway_info, metadata, self.compounds_list, self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')

    async def dmps_per_gene(self, methylation_file_path: Union[str, Path], methylation_pvalue_column: Optional[str] = None, methylation_pvalue_threshold: Optional[float] = None, methylation_genes_column: str = "methylation_gene_symbol",
                                                     probes_to_cgs: Optional[bool] = False, methylation_probe_column: str = "CG_ID",
                                                     benjamini_threshold: Optional[float] = None, count_threshold: Optional[int] = 2 , pathway_pvalue_threshold: Optional[float] = None):
        """
        Performs the DMPs per gene pipeline.

        Raises:
        TypeError: If the input_file_path is a list.

        ValueError: If the methylation file path is not provided or is invalid, or if there are no genes with a methylation profile.

        Prints:
        - Execution message.
        - Output folder path.
        - Parsing and collecting pathway information messages.
        - Completion message.

        Notes:
        - Calls helper functions to load and evaluate methylation metadata, filter KEGG pathways for genes with methylation,
        and draw KEGG pathways for genes with methylation.
        - The output files are located in the created output folder.
        """
        if isinstance(self.input_file_path , list):
            raise TypeError('Please provide a single input to perform \'DMPs per gene')
        
        print("Executing analysis : DMPs per gene...\n")

        folder_of_input = self.find_file_folder()    
        if probes_to_cgs:
            analysis_extension = 'methylation_quantification_probe_correction'
            print("Selected setting : Probe correction\n")
        else:
            analysis_extension = 'methylation_quantification'

        output_folder = self.get_output_folder(folder_of_input , analysis_extension)
        print(f'Output folder is {output_folder}\n')

        methylation_df = _hf.load_metadata(methylation_file_path, methylation_genes_column,
                                           methylation_pvalue_column, methylation_pvalue_threshold)
        if methylation_df.empty:
            raise ValueError("There are no genes with a methylation profile.")

        metadata = _hf.metadata_by_gene(methylation_df, methylation_genes_column, methylation_probe_column,
                                         probes_to_cgs=probes_to_cgs)

        print('Parsing input file...\n')
        parsed_out, all_genes = _hf.filter_kegg_pathways_genes(filepath=self.input_file_path,
                                                    sheet_name_paths=self.sheet_name_paths,
                                                    sheet_name_genes=self.sheet_name_genes,
                                                    genes_column=self.genes_column,
                                                    log2fc_column=self.log2fc_column,
                                                    count_threshold = count_threshold,
                                                    benjamini_threshold=benjamini_threshold,
                                                    raw_pvalue_threshold=pathway_pvalue_threshold)
        if len(parsed_out) == 0:
            raise ValueError("Could not detect pathways in the input file with the selected default & user settings. Check your input file and/or settings.")        
        elif len(parsed_out) >= 101:
            raise ValueError(f"A maximum of 100 pathways can me mapped. You requested {len(parsed_out)} pathways. Please adjust your input file or the filtering parameters.")
        print('Finished parsing input file\n')
        print('Collecting pathway info...')
        pathway_info = await _hf.collect_pathway_info_async(parsed_output=parsed_out)
        print('Finished collecting pathway info\n')
        with _hf.stage_output_folder(output_folder) as work_folder:
            _hf.generate_pathways_per_gene_spreadsheet(gene_list=all_genes, pathway_dict=parsed_out , name_extension=None, output_folder=work_folder)
            print('Mapping pathways...\n')
            _df.draw_KEGG_pathways_genes_with_methylation_quantification(
                parsed_out, pathway_info, metadata, self.compounds_list, self.save_to_eps, output_folder=work_folder)
        print(f'Done! \nOutput files are located in {output_folder}')
