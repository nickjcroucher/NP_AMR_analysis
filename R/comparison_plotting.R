#' Compute sliding-window GC content from one or more FASTA files
#'
#' @param fasta_files Character vector of FASTA file paths.
#' @param window      Sliding window size in bp (default 500).
#' @param step        Step size in bp; defaults to `max(1L, window %/% 5L)`.
#' @return A tibble with columns `bin_id`, `seq_id`, `pos`, `gc`, and `length`.
compute_gc_content <- function(fasta_files, window = 500L, step = NULL) {
  window <- as.integer(window)
  if (is.null(step)) step <- max(1L, window %/% 5L)
  step <- as.integer(step)
  stopifnot(window >= 1L, step >= 1L)

  purrr::map_dfr(fasta_files, function(fp) {
    lines <- readLines(fp, warn = FALSE)
    hdr_idx <- grep("^>", lines)
    if (length(hdr_idx) == 0L) return(tibble::tibble())
    bin_id <- tools::file_path_sans_ext(basename(fp))
    ends <- c(hdr_idx[-1L] - 1L, length(lines))

    purrr::map_dfr(seq_along(hdr_idx), function(i) {
      hdr <- sub("^>", "", lines[hdr_idx[i]])
      seq_id <- strsplit(trimws(hdr), "\\s+")[[1L]][1L]
      seq_str <- paste0(lines[(hdr_idx[i] + 1L):ends[i]], collapse = "")
      bases <- strsplit(toupper(seq_str), "", fixed = TRUE)[[1L]]
      n <- length(bases)
      if (n == 0L) return(tibble::tibble())

      w <- min(window, n)
      starts <- seq(1L, max(1L, n - w + 1L), by = step)
      is_gc <- as.integer(bases %in% c("G", "C"))
      is_atgc <- as.integer(bases %in% c("A", "T", "G", "C"))
      cs_gc <- c(0L, cumsum(is_gc))
      cs_atgc <- c(0L, cumsum(is_atgc))

      win_ends <- pmin(starts + w - 1L, n)
      gc_counts <- cs_gc[win_ends + 1L] - cs_gc[starts]
      atgc_counts <- cs_atgc[win_ends + 1L] - cs_atgc[starts]
      gc_prop <- ifelse(atgc_counts > 0L, gc_counts / atgc_counts, NA_real_)

      tibble::tibble(
        bin_id = bin_id,
        seq_id = seq_id,
        pos = (starts + win_ends) / 2,
        gc = gc_prop,
        length = n
      )
    })
  })
}

#' Plot a gggenomes locus comparison with flip support and separate red/blue
#' identity-gradient legends (red = same, blue = opposite direction).
#'
#' @param seqs         sequence tibble (from read_seqs())
#' @param feats        feature tibble (from read_feats())
#' @param links        link tibble (from read_paf()), must contain
#'                      seq_id, seq_id2, strand, de
#' @param flip_bins    character vector of bin_id(s) to flip (default: none).
#'                      With sync = TRUE, flipping the first plotted bin before
#'                      sync makes it the orientation reference for other bins.
#' @param sync         use gggenomes::sync() to orient bins automatically (default TRUE).
#' @param sync_link_track link track for sync; 1 is the PAF alignment track,
#'                      2 is the cluster track when clusters are supplied.
#' @param clusters     optional gggenomes cluster-membership table with feat_id
#'                      and cluster_id (one row per gene); not raw BLAST hits.
#' @param min_identity lower bound for both fill colourbars. Colourbars start
#'                      at the lowest observed match at or above this bound
#'                      unless `fixed_identity_scale = TRUE`, in which case
#'                      they always span `[min_identity, 1]` (default 0.90).
#' @param fixed_identity_scale logical; if TRUE, lock both identity colourbars
#'                      to `[min_identity, 1]` regardless of observed identity
#'                      so multi-panel figures share an identical scale.
#' @param show_legend  logical; if FALSE, hide per-panel legends (useful when
#'                      combining panels with a shared legend).
#' @param legend_y     vertical position of the legends within the panel (0 =
#'                      bottom, 1 = top; default 0.03).
#' @param scalebar_y   vertical position of the right-hand scale bar. NULL
#'                      (default) tracks legend_y, offset by 0.05.
#' @param legend_space space below the lowest sequence in bin-row units. NULL
#'                      (default) reserves space based on the number of bins;
#'                      increase manually for very short export heights.
#' @param sequence_names named list/vector: bin_id -> displayed bin label.
#'                        Plain text is displayed literally; valid plotmath
#'                        strings such as 'italic("Genus species")~"isolate"'
#'                        are formatted. Does not modify genomic IDs.
#' @param gene_annotations named list/vector: feat_id -> label shown above gene.
#'                         Plain text is displayed literally; plotmath labels
#'                         such as "italic(gene)" are formatted.
#' @param gene_colours named list/vector: feat_id -> fill colour. When clusters
#'                     are supplied, only these colours propagate within their
#'                     cluster; otherwise uncoloured genes stay white.
#' @param gene_legend_labels optional named character vector mapping fill colours
#'                           (e.g. `c(blue = "Resistance", pink = "Mobility & transfer")`)
#'                           to display labels for a gene colour key in the bottom legend.
#' @param gene_legend_title  title for the gene colour key (default `"Gene function"`).
#' @param gene_label_nudge_y vertical offset of gene labels in bin-row units
#'                           (default 0.12); increase to raise them further.
#' @param fasta_files  optional FASTA file path(s) used to compute sliding-window
#'                     GC content for the top sequence and plot it above the
#'                     linear comparison.
#' @param gc_data      optional precomputed GC data frame (with `pos`, `gc`, and
#'                     `seq_id` or `bin_id`) to plot above the top sequence.
#' @param gc_window    sliding-window size in bp when `fasta_files` is supplied
#'                     (default 500).
#' @param gc_height    height of the GC track in bin-row units (default 0.30).
#' @param gc_nudge_y   vertical offset of the GC track above the top sequence
#'                     in bin-row units (default 0.40).
plot_locus_comparison <- function(seqs, feats, links,
                                  flip_bins = character(0),
                                  min_identity = 0.90,
                                  max_identity = 1,
                                  fixed_identity_scale = FALSE,
                                  show_legend = TRUE,
                                  legend_y = 0.03,
                                  scalebar_y = NULL,
                                  legend_space = NULL,
                                  sequence_names = NULL,
                                  gene_annotations = NULL,
                                  gene_colours = NULL,
                                  gene_legend_labels = NULL,
                                  gene_legend_title = "Gene function",
                                  gene_label_nudge_y = 0.12,
                                  sync = TRUE,
                                  clusters = NULL,
                                  sync_link_track = 1,
                                  fasta_files = NULL,
                                  gc_data = NULL,
                                  gc_window = 500L,
                                  gc_height = 0.30,
                                  gc_nudge_y = 0.40) {
  
  if (is.null(scalebar_y)) scalebar_y <- legend_y + 0.05
  stopifnot(
    length(legend_y) == 1, is.finite(legend_y), legend_y >= 0, legend_y <= 1,
    length(scalebar_y) == 1, is.finite(scalebar_y), scalebar_y >= 0, scalebar_y <= 1,
    length(gene_label_nudge_y) == 1, is.finite(gene_label_nudge_y),
    gene_label_nudge_y >= 0,
    is.logical(sync), length(sync) == 1L, !is.na(sync),
    length(sync_link_track) == 1L, sync_link_track %in% c(1, 2)
  )
  if (!is.null(clusters)) {
    stopifnot(is.data.frame(clusters),
              all(c("feat_id", "cluster_id") %in% names(clusters)))
    clusters <- dplyr::distinct(clusters, feat_id, cluster_id)
    if (anyDuplicated(clusters$feat_id)) {
      stop("Each feat_id must belong to at most one cluster.")
    }
  }
  if (sync && sync_link_track == 2 && is.null(clusters)) {
    stop("sync_link_track = 2 requires clusters.")
  }
  if (!is.null(legend_space)) {
    stopifnot(length(legend_space) == 1, is.finite(legend_space), legend_space > 0)
  }
  if (is.null(legend_space)) {
    legend_space <- if (isTRUE(show_legend)) {
      max(1.2, 0.3 * dplyr::n_distinct(seqs$bin_id))
    } else {
      0.65
    }
  }
  
  # Mappings change display only; genomic IDs remain intact for links/flip.
  as_named_map <- function(x) {
    if (is.null(x)) return(NULL)
    x <- unlist(x, use.names = TRUE)
    stopifnot(is.character(x), !is.null(names(x)),
              all(nzchar(names(x))), !anyDuplicated(names(x)))
    x
  }
  bin_labels <- as_named_map(sequence_names)
  if (!is.null(bin_labels)) {
    bin_labels <- vapply(bin_labels, function(label) {
      # Accept italic(genus species) as shorthand for italic("genus species").
      label <- gsub(
        'italic\\(([[:alnum:]_]+(?:[[:space:]]+[[:alnum:]_]+)+)\\)',
        'italic("\\1")', label, perl = TRUE
      )
      expr <- tryCatch(parse(text = label), error = function(e) NULL)
      if (length(expr) == 1L && is.call(expr[[1L]])) label
      else encodeString(label, quote = '"')
    }, character(1))
  }
  annotation_map <- as_named_map(gene_annotations)
  colour_map <- as_named_map(gene_colours)
  
  if (!is.null(annotation_map)) {
    feats$gene_annotation <- unname(annotation_map[as.character(feats$feat_id)])
    feats$gene_annotation <- vapply(feats$gene_annotation, function(label) {
      if (is.na(label)) return(NA_character_)
      expr <- tryCatch(parse(text = label), error = function(e) NULL)
      if (length(expr) == 1L && is.call(expr[[1L]])) label
      else encodeString(label, quote = '"')
    }, character(1))
  }
  if (!is.null(colour_map)) {
    feats$gene_fill <- unname(colour_map[as.character(feats$feat_id)])
    if (!is.null(clusters)) {
      seeds <- clusters %>%
        mutate(gene_fill = unname(colour_map[as.character(feat_id)])) %>%
        filter(!is.na(gene_fill)) %>%
        distinct(cluster_id, gene_fill)
      if (anyDuplicated(seeds$cluster_id)) {
        stop("Conflicting gene_colours assigned to the same cluster.")
      }
      feats$gene_fill <- dplyr::coalesce(
        feats$gene_fill,
        unname(setNames(seeds$gene_fill, as.character(seeds$cluster_id))[
          as.character(clusters$cluster_id[match(feats$feat_id, clusters$feat_id)])
        ])
      )
    }
    feats$gene_fill[is.na(feats$gene_fill)] <- "white"
  }
  
  # Keep PAF strand unchanged for ribbon geometry. Colour is computed after
  # automatic and manual flips, from the actual final sequence orientations.
  links <- links %>% mutate(identity = 1 - de)
  
  observed_identity <- links$identity[is.finite(links$identity)]
  colour_min <- if (isTRUE(fixed_identity_scale)) {
    min_identity
  } else if (length(observed_identity)) {
    min(min_identity, min(observed_identity))
  } else {
    min_identity
  }
  if (colour_min >= max_identity) colour_min <- min_identity
  
  make_plot <- function(link_data) {
    q <- gggenomes::gggenomes(
      seqs  = seqs,
      genes = feats,
      links = link_data,
      adjacent_only = TRUE
    )
    if (!is.null(clusters)) q <- gggenomes::add_clusters(q, clusters)
    
    # Anchor sync to the requested orientation of the first plotted bin.
    # gggenomes::sync() orients later bins relative to the first bin.
    plotted_seqs <- gggenomes::pull_seqs(q)
    first_bin <- as.character(plotted_seqs$bin_id[which.max(plotted_seqs$y)])
    flip_first <- first_bin %in% flip_bins
    if (sync && flip_first) {
      q <- gggenomes::flip(q, tidyselect::all_of(first_bin))
    }
    if (sync) q <- gggenomes::sync(q, link_track = sync_link_track)
    
    # Without sync, flip every requested bin directly. With sync, apply
    # additional manual flips afterwards; do not undo the reference bin.
    remaining_flips <- if (sync && flip_first) setdiff(flip_bins, first_bin) else flip_bins
    for (b in remaining_flips) {
      q <- gggenomes::flip(q, tidyselect::all_of(b))
    }
    q
  }
  
  # Compare actual sequence orientation before/after sync and explicit flips.
  # Build twice so link display_strand can be set on the input links table;
  # gggenomes still receives the unmodified PAF strand for ribbon geometry.
  original <- gggenomes::gggenomes(seqs = seqs, genes = feats, links = links,
                        adjacent_only = TRUE)
  p <- make_plot(links)
  before <- gggenomes::pull_seqs(original) %>%
    select(seq_id, strand) %>%
    mutate(before_strand = as.character(strand))
  after <- gggenomes::pull_seqs(p) %>%
    select(seq_id, strand) %>%
    mutate(after_strand = as.character(strand))
  orientation <- before %>%
    select(seq_id, before_strand) %>%
    inner_join(after %>% select(seq_id, after_strand), by = "seq_id") %>%
    mutate(flipped = before_strand != after_strand)
  flipped_ids <- orientation$seq_id[!is.na(orientation$flipped) & orientation$flipped]
  links$display_strand <- if_else(
    xor(links$seq_id %in% flipped_ids, links$seq_id2 %in% flipped_ids),
    if_else(links$strand == "+", "-", "+"),
    as.character(links$strand)
  )
  p <- make_plot(links)
  
  # Keep the original strand for geometry; colour by post-flip orientation.
  p <- p + gggenomes::geom_seq()
  if (is.null(colour_map) && is.null(clusters)) {
    p <- p + gggenomes::geom_gene(fill = "white")
  } else if (is.null(colour_map)) {
    p <- p + gggenomes::geom_gene(aes(fill = cluster_id), show.legend = FALSE) +
      ggplot2::scale_fill_discrete(na.value = "white", guide = "none") +
      ggnewscale::new_scale_fill()
  } else {
    if (!is.null(gene_legend_labels)) {
      legend_cols <- names(gene_legend_labels)
      extra_cols <- setdiff(unique(stats::na.omit(feats$gene_fill)), legend_cols)
      all_vals <- stats::setNames(c(legend_cols, extra_cols), c(legend_cols, extra_cols))
      p <- p + gggenomes::geom_gene(aes(fill = gene_fill), show.legend = TRUE) +
        ggplot2::scale_fill_manual(
          name   = gene_legend_title,
          values = all_vals,
          breaks = legend_cols,
          labels = unname(gene_legend_labels),
          limits = legend_cols,
          drop   = FALSE,
          guide  = ggplot2::guide_legend(
            order = 3, direction = "horizontal", title.position = "top",
            nrow = 1,
            override.aes = list(colour = "black", linewidth = 0.4)
          )
        ) +
        ggnewscale::new_scale_fill()
    } else {
      p <- p + gggenomes::geom_gene(aes(fill = gene_fill), show.legend = FALSE) +
        ggplot2::scale_fill_identity(guide = "none") +
        ggnewscale::new_scale_fill()
    }
  }
  if (!is.null(annotation_map)) {
    p <- p + ggplot2::geom_text(
      data = gggenomes::genes(!is.na(gene_annotation)),
      aes(x = (x + xend) / 2, y = y + gene_label_nudge_y,
          label = gene_annotation),
      parse = TRUE, angle = 45, hjust = 0, vjust = 0,
      check_overlap = TRUE, show.legend = FALSE, inherit.aes = FALSE
    )
  }
  p <- p +
    gggenomes::geom_link(
      data = gggenomes::links(1, display_strand == "+"),
      aes(fill = identity),
      colour = "white",
      linewidth = 0.3
    ) +
    scale_fill_gradient(
      name   = "Identity \u2013 same direction",
      low    = "#fee8e8",
      high   = "#b30000",
      limits = c(colour_min, max_identity),
      breaks = c(colour_min, (colour_min + max_identity) / 2, max_identity),
      oob    = scales::squish,
      labels = scales::label_percent(accuracy = 0.1),
      guide  = guide_colourbar(
        order = 1, direction = "horizontal", title.position = "top",
        barwidth = grid::unit(3, "cm"), barheight = grid::unit(0.35, "cm")
      )
    ) +
    ggnewscale::new_scale_fill() +
    gggenomes::geom_link(
      data = gggenomes::links(1, display_strand == "-"),
      aes(fill = identity),
      colour = "white",
      linewidth = 0.3
    ) +
    scale_fill_gradient(
      name   = "Identity \u2013 opposite direction",
      low    = "#e3f2fd",
      high   = "#084594",
      limits = c(colour_min, max_identity),
      breaks = c(colour_min, (colour_min + max_identity) / 2, max_identity),
      oob    = scales::squish,
      labels = scales::label_percent(accuracy = 0.1),
      guide  = guide_colourbar(
        order = 2, direction = "horizontal", title.position = "top",
        barwidth = grid::unit(3, "cm"), barheight = grid::unit(0.35, "cm")
      )
    )
  
  # Optional GC content track above the top sequence
  if (is.null(gc_data) && !is.null(fasta_files)) {
    gc_data <- compute_gc_content(fasta_files, window = gc_window)
  }
  top_y_expand <- NULL
  if (!is.null(gc_data) && nrow(gc_data) > 0L) {
    plotted_final <- gggenomes::pull_seqs(p)
    top_seq <- plotted_final[which.max(plotted_final$y), ]
    top_gc <- if ("seq_id" %in% names(gc_data)) {
      dplyr::filter(gc_data, .data$seq_id == top_seq$seq_id)
    } else {
      tibble::tibble()
    }
    if (nrow(top_gc) == 0L && "bin_id" %in% names(gc_data)) {
      top_gc <- dplyr::filter(gc_data, .data$bin_id == top_seq$bin_id)
    }
    if (nrow(top_gc) == 0L && !("seq_id" %in% names(gc_data)) && !("bin_id" %in% names(gc_data))) {
      top_gc <- gc_data
    }
    if (nrow(top_gc) == 0L) {
      warning(
        "GC track skipped: no rows in `gc_data` matched top sequence seq_id = '",
        top_seq$seq_id, "' or bin_id = '", top_seq$bin_id, "'."
      )
    } else {
      y_mid <- top_seq$y + gc_nudge_y + gc_height / 2
      x_left <- min(top_seq$x, top_seq$xend)
      x_right <- max(top_seq$x, top_seq$xend)
      top_gc <- top_gc |>
        dplyr::filter(is.finite(.data$gc)) |>
        dplyr::mutate(
          x = if (identical(as.character(top_seq$strand), "-")) {
            x_left + (top_seq$length - .data$pos)
          } else {
            x_left + .data$pos
          }
        ) |>
        dplyr::arrange(.data$x)

      mean_gc <- mean(top_gc$gc, na.rm = TRUE)
      max_dev <- max(abs(top_gc$gc - mean_gc), 0.05, na.rm = TRUE)
      top_gc <- top_gc |>
        dplyr::mutate(
          y_mid = y_mid,
          y_gc = y_mid + ((.data$gc - mean_gc) / max_dev) * (gc_height / 2)
        )

      p <- p +
        ggplot2::annotate(
          "segment",
          x = x_left, xend = x_right,
          y = y_mid, yend = y_mid,
          colour = "grey60", linetype = "dashed", linewidth = 0.3
        ) +
        ggplot2::geom_ribbon(
          data = top_gc,
          aes(x = .data$x, ymin = .data$y_mid, ymax = .data$y_gc),
          fill = "grey45", alpha = 0.5,
          inherit.aes = FALSE
        ) +
        ggplot2::geom_line(
          data = top_gc,
          aes(x = .data$x, y = .data$y_gc),
          colour = "grey20", linewidth = 0.35,
          inherit.aes = FALSE
        ) +
        ggplot2::annotate(
          "text",
          x = x_left,
          y = y_mid,
          label = sprintf("GC%% (mean %.0f%%) ", mean_gc * 100),
          hjust = 1,
          size = 2.8
        )
      top_y_expand <- top_seq$y + gc_nudge_y + gc_height + 0.1
    }
  }

  # Reserve a dedicated band under the lowest bin. Expanding only the y range
  # keeps every sequence and link at its original genomic plot coordinates.
  if (is.null(bin_labels)) {
    p <- p + gggenomes::geom_bin_label()
  } else {
    p <- p + gggenomes::geom_bin_label(aes(label = ifelse(
      bin_id %in% names(bin_labels),
      unname(bin_labels[as.character(bin_id)]),
      encodeString(as.character(bin_id), quote = '"')
    )), parse = TRUE)
  }
  p_out <- p +
    ggplot2::expand_limits(y = c(min(gggenomes::pull_seqs(p)$y) - legend_space, top_y_expand)) +
    gggenomes::geom_scalebar(
      x = 0.90, y = scalebar_y, length = 0.10,
      label_position = "above", guide_x = "none"
    ) +
    labs(x = NULL)
  if (isTRUE(show_legend)) {
    p_out + theme(
      axis.title.x = element_blank(),
      legend.position = "inside",
      legend.position.inside = c(0.02, legend_y),
      legend.justification = c(0, 0),
      legend.box = "horizontal",
      legend.spacing.x = grid::unit(0.4, "cm")
    )
  } else {
    p_out + theme(
      axis.title.x = element_blank(),
      legend.position = "none"
    )
  }
}

#' Build a standalone common legend grob matching `plot_locus_comparison()`
#'
#' Produces a combined legend containing the same-direction and opposite-direction
#' identity colourbars (locked to `[min_identity, 1]`) alongside a unified
#' gene-function colour key for multi-panel locus comparison figures.
#'
#' @param gene_legend_labels Named character vector mapping hex fill colours to
#'                           display labels (or NULL to omit the gene key).
#' @param min_identity       Lower bound of both identity colourbars (default 0.90).
#' @param gene_legend_title  Title for the gene colour key (default `"Gene function"`).
#' @param gene_legend_nrow   Number of rows for the gene colour key (default 1).
#' @param legend_box         Arrangement of legend components (`"horizontal"` or `"vertical"`).
#' @param text_size          Legend text font size in pt (default 9).
#' @param title_size         Legend title font size in pt (default 10).
#' @return A grob suitable for `cowplot::plot_grid()`.
build_comparison_legend <- function(gene_legend_labels = NULL,
                                    min_identity = 0.90,
                                    gene_legend_title = "Gene function",
                                    gene_legend_nrow = 1L,
                                    legend_box = "horizontal",
                                    text_size = 9,
                                    title_size = 10) {
  df_id <- tibble::tibble(
    x = c(1, 2),
    y = c(1, 1),
    id = c(min_identity, 1)
  )
  p_leg <- ggplot2::ggplot(df_id, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_point(ggplot2::aes(fill = id), shape = 22, size = 4) +
    ggplot2::scale_fill_gradient(
      name   = "Identity \u2013 same direction",
      low    = "#fee8e8",
      high   = "#b30000",
      limits = c(min_identity, 1),
      breaks = c(min_identity, (min_identity + 1) / 2, 1),
      oob    = scales::squish,
      labels = scales::label_percent(accuracy = 0.1),
      guide  = ggplot2::guide_colourbar(
        order = 1, direction = "horizontal", title.position = "top",
        barwidth = grid::unit(3.2, "cm"), barheight = grid::unit(0.38, "cm")
      )
    ) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_point(ggplot2::aes(fill = id), shape = 22, size = 4) +
    ggplot2::scale_fill_gradient(
      name   = "Identity \u2013 opposite direction",
      low    = "#e3f2fd",
      high   = "#084594",
      limits = c(min_identity, 1),
      breaks = c(min_identity, (min_identity + 1) / 2, 1),
      oob    = scales::squish,
      labels = scales::label_percent(accuracy = 0.1),
      guide  = ggplot2::guide_colourbar(
        order = 2, direction = "horizontal", title.position = "top",
        barwidth = grid::unit(3.2, "cm"), barheight = grid::unit(0.38, "cm")
      )
    )

  if (!is.null(gene_legend_labels) && length(gene_legend_labels) > 0L) {
    legend_cols <- names(gene_legend_labels)
    lbl_vals <- if (is.list(gene_legend_labels)) {
      do.call(expression, unname(gene_legend_labels))
    } else {
      unname(gene_legend_labels)
    }
    df_gene <- tibble::tibble(
      x = seq_along(legend_cols),
      y = 1,
      gene_fill = factor(legend_cols, levels = legend_cols)
    )
    all_vals <- stats::setNames(legend_cols, legend_cols)
    p_leg <- p_leg +
      ggnewscale::new_scale_fill() +
      ggplot2::geom_point(
        data = df_gene,
        ggplot2::aes(x = x, y = y, fill = gene_fill),
        shape = 22, size = 4, colour = "black"
      ) +
      ggplot2::scale_fill_manual(
        name   = gene_legend_title,
        values = all_vals,
        breaks = legend_cols,
        labels = lbl_vals,
        limits = legend_cols,
        drop   = FALSE,
        guide  = ggplot2::guide_legend(
          order = 3, direction = "horizontal", title.position = "top",
          nrow = as.integer(gene_legend_nrow),
          override.aes = list(shape = 22, size = 4.5, colour = "black", stroke = 0.5)
        )
      )
  }

  p_leg <- p_leg +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "bottom",
      legend.box = legend_box,
      legend.box.just = "left",
      legend.spacing.x = grid::unit(0.6, "cm"),
      legend.spacing.y = grid::unit(0.25, "cm"),
      legend.title = ggplot2::element_text(size = title_size),
      legend.text = ggplot2::element_text(size = text_size)
    )

  grob <- cowplot::get_plot_component(p_leg, "guide-box-bottom", return_all = TRUE)
  if (inherits(grob, "grob")) grob else grob[[1L]]
}

#' Load and plot an AMR locus comparison from an AMR loci directory
#'
#' @param locus            Locus prefix (e.g. `"ssuD"` or `"recB"`).
#' @param gene_annotations Named list/vector of gene annotations.
#' @param sequence_names   Named list/vector of sequence display labels.
#' @param reverse_bins     Logical; reverse the input file order (default FALSE).
#' @param amr_dir          Directory containing `<locus>_locus.*` files.
#' @param ...              Additional arguments passed to `plot_locus_comparison()`.
plot_amr_locus_comparison <- function(locus,
                                      gene_annotations = NULL,
                                      sequence_names = NULL,
                                      reverse_bins = FALSE,
                                      amr_dir = "./AMR_loci/",
                                      ...) {
  fasta_files <- sort(list.files(
    amr_dir,
    pattern = paste0(locus, "_locus\\.fa$"),
    full.names = TRUE
  ))
  gff_files <- sort(list.files(
    amr_dir,
    pattern = paste0(locus, "_locus\\.gff(3)?(\\.gz)?$"),
    full.names = TRUE
  ))
  if (isTRUE(reverse_bins)) {
    fasta_files <- rev(fasta_files)
    gff_files <- rev(gff_files)
  }

  seqs <- gggenomes::read_seqs(fasta_files, .id = "bin_id")
  feats <- gggenomes::read_feats(gff_files, .id = "bin_id") |>
    dplyr::filter(.data$type == "CDS")
  links <- gggenomes::read_paf(file.path(amr_dir, paste0(locus, "_locus_comp.paf")))

  plot_locus_comparison(
    seqs,
    feats,
    links,
    gene_annotations = gene_annotations,
    sequence_names = sequence_names,
    ...
  )
}