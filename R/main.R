#' DNA Sequence Encoding
#'
#' Encodes DNA sequence strings into position feature matrices.
#'
#' @param dna_strings A character vector of DNA sequences
#' @return A data frame with each column representing a nucleotide position
#' @export
#' @examples
#' sequences <- c("ATCG", "GCTA", "TTAA", "CCGG")
#' encoded_data <- dna_encoding(sequences)
#' print(encoded_data)
dna_encoding <- function(dna_strings) {
  sequence_length <- nchar(dna_strings[1])
  sequence_matrix <- matrix(
    unlist(strsplit(dna_strings, "")),
    ncol = sequence_length,
    byrow = TRUE
  )

  colnames(sequence_matrix) <- paste0("nt_pos", 1:sequence_length)
  sequence_df <- as.data.frame(sequence_matrix)

  # Convert to factors with consistent levels
  sequence_df[] <- lapply(sequence_df, factor, levels = c("A", "T", "C", "G"))

  return(sequence_df)
}

#' Predict m6A Sites Across Multiple Sequences
#'
#' Performs batch prediction of m6A modification sites for multiple sequences.
#'
#' @param ml_fit A trained machine learning model object
#' @param feature_df Data frame containing sequence features
#' @param positive_threshold Probability threshold for positive classification (default: 0.5)
#' @return Enhanced data frame with prediction probabilities and classifications
#' @importFrom randomForest randomForest
#' @importFrom stats predict
#' @export
#' @examples
#' # Load model and example data
#' ml_model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' example_data <- read.csv(system.file("extdata", "m6A_input_example.csv",
#'                                      package = "m6APrediction"))
#'
#' # Perform batch prediction
#' results <- prediction_multiple(ml_model, example_data, positive_threshold = 0.6)
#' print(results)
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5) {
  required_columns <- c("gc_content", "RNA_type", "RNA_region", "exon_length",
                        "distance_to_junction", "evolutionary_conservation", "DNA_5mer")

  # Validate input data structure
  if (!all(required_columns %in% colnames(feature_df))) {
    stop("Input data frame missing required columns")
  }

  # Ensure factor levels match training data
  feature_df$RNA_type <- factor(
    feature_df$RNA_type,
    levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene")
  )

  feature_df$RNA_region <- factor(
    feature_df$RNA_region,
    levels = c("CDS", "intron", "3'UTR", "5'UTR")
  )

  # Encode DNA sequences and select relevant positions
  dna_encoded <- dna_encoding(feature_df$DNA_5mer)
  dna_features <- dna_encoded[, c("nt_pos1", "nt_pos2", "nt_pos4", "nt_pos5")]

  # Combine all features for prediction
  prediction_features <- cbind(
    feature_df[setdiff(required_columns, "DNA_5mer")],
    dna_features
  )

  colnames(prediction_features) <- make.names(colnames(prediction_features))

  # Generate predictions
  probability_predictions <- predict(
    ml_fit,
    newdata = prediction_features,
    type = "prob"
  )

  # Augment original data with predictions
  feature_df$predicted_m6A_prob <- probability_predictions[, "Positive"]
  feature_df$predicted_m6A_status <- ifelse(
    feature_df$predicted_m6A_prob > positive_threshold,
    "Positive",
    "Negative"
  )

  return(feature_df)
}

#' Predict m6A Sites for Single Sequence
#'
#' Predicts m6A modification sites for an individual sequence.
#'
#' @param ml_fit A trained machine learning model object
#' @param gc_content Numeric GC content value
#' @param RNA_type Character specifying RNA type
#' @param RNA_region Character specifying RNA region
#' @param exon_length Numeric exon length
#' @param distance_to_junction Numeric distance to junction
#' @param evolutionary_conservation Numeric conservation score
#' @param DNA_5mer Character string of 5-mer DNA sequence
#' @param positive_threshold Probability threshold for positive classification (default: 0.5)
#' @return Named vector containing prediction probability and classification
#' @export
#' @examples
#' # Load model
#' rf_model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#'
#' # Predict single sequence
#' result <- prediction_single(
#'   ml_fit = rf_model,
#'   gc_content = 0.6,
#'   RNA_type = "mRNA",
#'   RNA_region = "CDS",
#'   exon_length = 12,
#'   distance_to_junction = 5,
#'   evolutionary_conservation = 0.8,
#'   DNA_5mer = "ATCGAT",
#'   positive_threshold = 0.5
#' )
#' print(result)
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region,
                              exon_length, distance_to_junction,
                              evolutionary_conservation, DNA_5mer,
                              positive_threshold = 0.5) {

  single_sequence_data <- data.frame(
    gc_content = gc_content,
    RNA_type = RNA_type,
    RNA_region = RNA_region,
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer,
    stringsAsFactors = FALSE
  )

  # Set factor levels to match training data
  single_sequence_data$RNA_type <- factor(
    single_sequence_data$RNA_type,
    levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene")
  )

  single_sequence_data$RNA_region <- factor(
    single_sequence_data$RNA_region,
    levels = c("CDS", "intron", "3'UTR", "5'UTR")
  )

  # Reuse batch prediction function
  prediction_result <- prediction_multiple(
    ml_fit,
    single_sequence_data,
    positive_threshold
  )

  # Format results as named vector
  result_vector <- c(
    prediction_result$predicted_m6A_prob,
    as.character(prediction_result$predicted_m6A_status)
  )

  names(result_vector) <- c("predicted_m6A_prob", "predicted_m6A_status")

  return(result_vector)
}

