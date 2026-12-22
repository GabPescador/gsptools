#' Transforms diann report.tsv into fragment input file for SAINTq
#'
#' Takes diann report.tsv file and metadata.xlsx as input and outputs SAINTq input file with T/C and bait names.
#'
#' @param inputPath Path where metadata.xlsx and report.tsv are.
#' @param outputPath Path where output files are saved.
#' @param jobname Name of job (e.g., PROT-1256).
#' @return Saves SAINTq input table.
#' @keywords internal
#' @export

diannFragmentToSaintq <- function(inputPath, outputPath, jobname) {
  
  metadata <- read_excel(here::here(inputPath, "/sample_metadata.xlsx")) %>%
    filter(type %in% c("T", "C")) %>%
    arrange(factor(type, levels = c("T", "C")),            # test columns first, then controls
            match(group, unique(group)), replicate)        # keep each bait's replicates contiguous
  
  report <- fread(here::here(inputPath, "/report.tsv")) %>%
    rename(sample_id = Run) %>%
    filter(!str_detect(`All Mapped Proteins`, "^contam_")) %>% # strips contaminants
    filter(!str_detect(`All Mapped Genes`, "^KRT")) %>% # for human samples, strips keratin
    filter(Q.Value <= 0.01) %>%
    left_join(., metadata[,c("sample_id", "shortname", "group", "type")], by="sample_id") %>%
    filter(type %in% c("T", "C")) %>%
    select(sample_id, shortname, Genes, `All Mapped Proteins`, Protein.Group, Precursor.Id, Stripped.Sequence, Precursor.Charge,
           all_of(names(.)[str_detect(names(.), "^Fr\\.[0-9]+\\.")])) %>%
    pivot_longer(
      cols = all_of(names(.)[str_detect(names(.), "^Fr\\.[0-9]+\\.")]),
      names_to = c("Fr_index", ".value"),
      names_pattern = "Fr\\.([0-9]+)\\.(.+)"
    ) %>%
    rename(Fragment_raw = Id) %>%
    filter(!is.na(Fragment_raw), Quantity > 0) %>%
    mutate(
      ion_series  = str_extract(Fragment_raw, "^[a-zA-Z]+[0-9]+"),      # e.g. "y7"
      loss_type   = str_extract(Fragment_raw, "(?<=-)[^\\^]+"),          # e.g. "unknown"
      frag_charge = str_extract(Fragment_raw, "(?<=\\^)[0-9]+"),         # e.g. "1"
      Fragment    = paste0("+", Precursor.Charge, ion_series, "+", frag_charge)
    ) %>%
    select(shortname, Genes, `All Mapped Proteins`, Precursor.Id, Fragment, Quantity) %>%
    rename(Protein = Genes,
           Protein_groups = `All Mapped Proteins`,
           Peptide = Precursor.Id) %>%
    pivot_wider(names_from = "shortname",
                values_from = "Quantity") %>%
    mutate(across(where(is.numeric), \(x) tidyr::replace_na(x, 0))) %>%
    mutate(Peptide = str_remove_all(Peptide, "\\(UniMod:\\d+\\)"))
  
  # --- Keep Protein/Peptide/Fragment (drops Protein_groups) + samples in metadata order ---
  body <- report %>% select(Protein, Peptide, Fragment, all_of(metadata$shortname))
  
  header <- rbind(
    c("", "", "", metadata$type),
    c("", "", "", metadata$group),
    names(body)
  )
  
  write.table(header, here::here(outputPath, "saintq_results", paste0(jobname, "_SAINTq_frag_level.tsv")), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  data.table::fwrite(body, here::here(outputPath, "saintq_results", paste0(jobname, "_SAINTq_frag_level.tsv")), sep = "\t", append = TRUE, col.names = FALSE)
  
}