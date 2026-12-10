



suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- normalizePath(".")
input_dir <- Sys.getenv("CELLCHAT_INPUT_DIR", unset = file.path(project_dir, "08_cellchat", "SC"))
out_dir <- if (length(args) >= 1L && nzchar(args[1])) args[1] else input_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

scopes_env <- Sys.getenv("CELLCHAT_SCOPES", unset = "coarse,myeloid")
scopes_to_run <- trimws(unlist(strsplit(scopes_env, ",")))
scopes_to_run <- scopes_to_run[scopes_to_run %in% c("coarse", "myeloid")]
if (length(scopes_to_run) == 0L) {
  stop("CELLCHAT_SCOPES 必须包含 coarse 或 myeloid")
}


coarse_levels <- c(
  "T_cell", "epithelial", "B_cell", "Plasma_cell", "myeloid",
  "Fibroblast", "Tuft_cell", "mural", "endothelial", "Mast_cell",
  "ILC"
)
coarse_cols <- c(
  T_cell      = "#4477AA",
  epithelial  = "#DFB43A",
  B_cell      = "#332288",
  Plasma_cell = "#AA4499",
  myeloid     = "#0099B4",
  Fibroblast  = "#E07B39",
  Tuft_cell   = "#88CCEE",
  mural       = "#8C564B",
  endothelial = "#5B6B82",
  Mast_cell   = "#CC6677",
  ILC         = "#117777"
)
coarse_partners <- setdiff(coarse_levels, "myeloid")


myeloid_palette <- c(
  "#4477AA", "#E07B39", "#AA4499", "#0099B4", "#DFB43A",
  "#5B6B82", "#117777", "#CC6677", "#8C564B", "#332288",
  "#88CCEE", "#7A68A6"
)




for (condition in c("Normal", "Tumor")) {
  for (scope in scopes_to_run) {
    stem <- paste("Fig7", condition, scope, sep = "_")
    cnt_path <- file.path(input_dir, paste0(stem, "_counts.csv"))
    wt_path <- file.path(input_dir, paste0(stem, "_weights.csv"))
    cn <- read.csv(cnt_path, check.names = FALSE, stringsAsFactors = FALSE)
    wt <- read.csv(wt_path, check.names = FALSE, stringsAsFactors = FALSE)

    raw_groups <- as.character(cn[[1]])
    n_mat <- as.matrix(cn[, -1, drop = FALSE])
    w_mat <- as.matrix(wt[, -1, drop = FALSE])
    rownames(n_mat) <- rownames(w_mat) <- raw_groups
    colnames(n_mat) <- names(cn)[-1]
    colnames(w_mat) <- names(wt)[-1]
    stopifnot(
      identical(colnames(n_mat), raw_groups),
      identical(colnames(w_mat), raw_groups),
      identical(as.character(wt[[1]]), raw_groups)
    )

    if (scope == "coarse") {
      expected_edges <- if (condition == "Normal") 1102L else 1626L
      stopifnot(sum(n_mat) == expected_edges, setequal(raw_groups, coarse_levels))
      groups <- coarse_levels
      n_mat <- n_mat[groups, groups, drop = FALSE]
      w_mat <- w_mat[groups, groups, drop = FALSE]
      cols <- coarse_cols[groups]
    } else {
      expected_edges <- if (condition == "Normal") 218L else 1249L
      stopifnot(sum(n_mat) == expected_edges)
      groups <- raw_groups
      cols <- setNames(myeloid_palette[seq_along(groups)], groups)
    }

    n_grp <- length(groups)
    angles <- pi / 2 - seq(0, n_grp - 1L) * (2 * pi / n_grp)
    node_x <- cos(angles)
    node_y <- sin(angles)

    
    lab_r <- rep(1.30, n_grp)
    lab_hjust <- rep(0.5, n_grp)
    lab_vjust <- rep(0.5, n_grp)
    for (k in seq_len(n_grp)) {
      ca <- cos(angles[k])
      sa <- sin(angles[k])
      if (ca > 0.20) {
        lab_hjust[k] <- 0
        lab_vjust[k] <- 0.5
        lab_r[k] <- 1.28
      } else if (ca < -0.20) {
        lab_hjust[k] <- 1
        lab_vjust[k] <- 0.5
        lab_r[k] <- 1.28
      } else if (sa > 0) {
        lab_hjust[k] <- 0.5
        lab_vjust[k] <- 0
        lab_r[k] <- 1.29
      } else {
        lab_hjust[k] <- 0.5
        lab_vjust[k] <- 1
        lab_r[k] <- 1.29
      }
    }

    node_base <- data.frame(
      group = groups,
      x = node_x,
      y = node_y,
      lx = lab_r * cos(angles),
      ly = lab_r * sin(angles),
      hjust = lab_hjust,
      vjust = lab_vjust,
      col = unname(cols[groups]),
      stringsAsFactors = FALSE
    )

    net_panels <- list()
    panel_specs <- list(
      list(mat = n_mat, title = "Number of interactions"),
      list(mat = w_mat, title = "Interaction strength")
    )

    for (p_idx in seq_along(panel_specs)) {
      mat <- panel_specs[[p_idx]]$mat
      ptitle <- panel_specs[[p_idx]]$title
      max_val <- max(mat)
      if (max_val <= 0) {
        max_val <- 1
      }

      tot_deg <- rowSums(mat) + colSums(mat)
      deg_max <- max(tot_deg)
      if (deg_max <= 0) {
        deg_max <- 1
      }
      ndf <- node_base
      ndf$node_size <- 2.4 + 2.2 * (tot_deg / deg_max)

      
      edge_list <- list()
      loop_list <- list()
      edge_id <- 0L
      t_seq <- seq(0, 1, length.out = 26L)

      for (u in seq_len(n_grp)) {
        for (v in seq_len(n_grp)) {
          val <- as.numeric(mat[u, v])
          if (val <= 0) {
            next
          }
          w_norm <- val / max_val
          lw <- 0.16 + 1.45 * (w_norm^0.85)
          al <- 0.22 + 0.68 * (w_norm^0.70)
          edge_id <- edge_id + 1L

          if (u != v) {
            x1 <- node_x[u]
            y1 <- node_y[u]
            x2 <- node_x[v]
            y2 <- node_y[v]
            dx <- x2 - x1
            dy <- y2 - y1
            dist_uv <- sqrt(dx * dx + dy * dy)
            ux <- dx / dist_uv
            uy <- dy / dist_uv
            
            sx <- x1 + 0.08 * ux
            sy <- y1 + 0.08 * uy
            ex <- x2 - 0.105 * ux
            ey <- y2 - 0.105 * uy
            
            mx <- 0.5 * (sx + ex)
            my <- 0.5 * (sy + ey)
            nx_perp <- -uy
            ny_perp <- ux
            cx <- 0.26 * mx + 0.095 * nx_perp
            cy <- 0.26 * my + 0.095 * ny_perp

            bx <- (1 - t_seq)^2 * sx + 2 * (1 - t_seq) * t_seq * cx + t_seq^2 * ex
            by <- (1 - t_seq)^2 * sy + 2 * (1 - t_seq) * t_seq * cy + t_seq^2 * ey

            edge_list[[length(edge_list) + 1L]] <- data.frame(
              eid = edge_id,
              x = bx,
              y = by,
              val = val,
              lw = lw,
              al = al,
              col = unname(cols[u]),
              stringsAsFactors = FALSE
            )
          } else {
            
            a0 <- angles[u]
            p0x <- node_x[u] + 0.05 * cos(a0 + 0.50)
            p0y <- node_y[u] + 0.05 * sin(a0 + 0.50)
            p3x <- node_x[u] + 0.05 * cos(a0 - 0.50)
            p3y <- node_y[u] + 0.05 * sin(a0 - 0.50)
            p1x <- node_x[u] + 0.24 * cos(a0 + 0.45)
            p1y <- node_y[u] + 0.24 * sin(a0 + 0.45)
            p2x <- node_x[u] + 0.24 * cos(a0 - 0.45)
            p2y <- node_y[u] + 0.24 * sin(a0 - 0.45)

            lx_c <- (1 - t_seq)^3 * p0x + 3 * (1 - t_seq)^2 * t_seq * p1x +
              3 * (1 - t_seq) * t_seq^2 * p2x + t_seq^3 * p3x
            ly_c <- (1 - t_seq)^3 * p0y + 3 * (1 - t_seq)^2 * t_seq * p1y +
              3 * (1 - t_seq) * t_seq^2 * p2y + t_seq^3 * p3y

            loop_list[[length(loop_list) + 1L]] <- data.frame(
              eid = edge_id,
              x = lx_c,
              y = ly_c,
              val = val,
              lw = lw,
              al = min(0.90, al + 0.08),
              col = unname(cols[u]),
              stringsAsFactors = FALSE
            )
          }
        }
      }

      p_net <- ggplot()

      
      if (length(loop_list) > 0L) {
        loop_df <- do.call(rbind, loop_list)
        loop_ord <- order(loop_df$val, loop_df$eid)
        loop_df <- loop_df[loop_ord, , drop = FALSE]
        loop_df$eid <- factor(loop_df$eid, levels = unique(loop_df$eid))
        p_net <- p_net +
          geom_path(
            data = loop_df,
            aes(x = x, y = y, group = eid, linewidth = lw, alpha = al, color = col),
            lineend = "round",
            show.legend = FALSE
          )
      }

      
      if (length(edge_list) > 0L) {
        edge_df <- do.call(rbind, edge_list)
        edge_ord <- order(edge_df$val, edge_df$eid)
        edge_df <- edge_df[edge_ord, , drop = FALSE]
        edge_df$eid <- factor(edge_df$eid, levels = unique(edge_df$eid))
        p_net <- p_net +
          geom_path(
            data = edge_df,
            aes(x = x, y = y, group = eid, linewidth = lw, alpha = al, color = col),
            lineend = "round",
            arrow = arrow(length = unit(1.05, "mm"), angle = 18, type = "closed"),
            show.legend = FALSE
          )
      }

      p_net <- p_net +
        geom_point(
          data = ndf,
          aes(x = x, y = y, fill = col, size = node_size),
          shape = 21,
          color = "white",
          stroke = 0.45,
          show.legend = FALSE
        ) +
        geom_text(
          data = ndf,
          aes(x = lx, y = ly, label = group, hjust = hjust, vjust = vjust),
          size = 8.0 / .pt,
          color = "#111111",
          family = "sans"
        ) +
        scale_color_identity() +
        scale_fill_identity() +
        scale_linewidth_identity() +
        scale_alpha_identity() +
        scale_size_identity() +
        coord_fixed(xlim = c(-2.32, 2.32), ylim = c(-1.54, 1.56), clip = "off") +
        labs(title = ptitle) +
        theme_void(base_size = 8.5) +
        theme(
          plot.title = element_text(size = 9.0, face = "bold", hjust = 0.5, color = "#111111", margin = margin(b = 1)),
          plot.margin = margin(2, 1, 2, 1)
        )

      net_panels[[p_idx]] <- p_net
    }

    p_net_comb <- net_panels[[1]] + net_panels[[2]] + plot_layout(ncol = 2)
    ggsave(
      file.path(out_dir, paste0(stem, "_network.pdf")),
      p_net_comb,
      width = 5.71,
      height = 2.78,
      device = cairo_pdf,
      limitsize = FALSE
    )
    ggsave(
      file.path(out_dir, paste0(stem, "_network.png")),
      p_net_comb,
      width = 5.71,
      height = 2.78,
      dpi = 600,
      bg = "white",
      limitsize = FALSE
    )
    cat(sprintf("NET_OK %s edges=%d groups=%d\n", stem, sum(n_mat), n_grp))
  }
}




for (condition in c("Normal", "Tumor")) {
  for (scope in scopes_to_run) {
    stem <- paste("Fig7", condition, scope, sep = "_")
    cnt_path <- file.path(input_dir, paste0(stem, "_counts.csv"))
    wt_path <- file.path(input_dir, paste0(stem, "_weights.csv"))
    cn <- read.csv(cnt_path, check.names = FALSE, stringsAsFactors = FALSE)
    wt <- read.csv(wt_path, check.names = FALSE, stringsAsFactors = FALSE)

    raw_groups <- as.character(cn[[1]])
    n_mat <- as.matrix(cn[, -1, drop = FALSE])
    w_mat <- as.matrix(wt[, -1, drop = FALSE])
    rownames(n_mat) <- rownames(w_mat) <- raw_groups
    colnames(n_mat) <- names(cn)[-1]
    colnames(w_mat) <- names(wt)[-1]
    stopifnot(
      identical(colnames(n_mat), raw_groups),
      identical(colnames(w_mat), raw_groups),
      identical(as.character(wt[[1]]), raw_groups)
    )

    if (scope == "coarse") {
      expected_edges <- if (condition == "Normal") 1102L else 1626L
      stopifnot(sum(n_mat) == expected_edges, setequal(raw_groups, coarse_levels))
      groups <- coarse_levels
      n_mat <- n_mat[groups, groups, drop = FALSE]
      w_mat <- w_mat[groups, groups, drop = FALSE]
      cols <- coarse_cols[groups]
    } else {
      expected_edges <- if (condition == "Normal") 218L else 1249L
      stopifnot(sum(n_mat) == expected_edges)
      groups <- raw_groups
      cols <- setNames(myeloid_palette[seq_along(groups)], groups)
    }

    row_levels <- rev(groups)
    col_levels <- groups

    
    df_n <- expand.grid(sender = groups, receiver = groups, stringsAsFactors = FALSE)
    df_n$val <- as.numeric(n_mat[cbind(df_n$sender, df_n$receiver)])
    df_n$sender <- factor(df_n$sender, levels = row_levels)
    df_n$receiver <- factor(df_n$receiver, levels = col_levels)

    in_n <- data.frame(receiver = factor(groups, levels = col_levels), sum_val = as.numeric(colSums(n_mat)))
    out_n <- data.frame(sender = factor(groups, levels = row_levels), sum_val = as.numeric(rowSums(n_mat)))
    max_in_n <- max(in_n$sum_val)
    max_out_n <- max(out_n$sum_val)

    p_top_n <- ggplot(in_n, aes(x = receiver, y = sum_val)) +
      geom_col(fill = "#2F5E94", color = "#1C3B60", linewidth = 0.22, width = 0.72) +
      scale_y_continuous(
        limits = c(0, max_in_n * 1.05),
        breaks = c(0, max_in_n),
        labels = c("0", as.character(round(max_in_n))),
        expand = expansion(mult = c(0, 0))
      ) +
      labs(title = "Count", x = NULL, y = NULL) +
      theme_classic(base_size = 8) +
      theme(
        plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5, color = "#111111", margin = margin(b = 2)),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_line(linewidth = 0.35, color = "#333333"),
        axis.line.y = element_line(linewidth = 0.35, color = "#333333"),
        axis.ticks.y = element_line(linewidth = 0.35, color = "#333333"),
        axis.text.y = element_text(size = 7.5, color = "#222222"),
        plot.margin = margin(2, 1, 1, 2)
      )

    p_hm_n <- ggplot(df_n, aes(x = receiver, y = sender, fill = val)) +
      geom_tile(color = "#E6E6E6", linewidth = 0.25) +
      scale_fill_gradientn(
        colors = c("#FFFFFF", "#B7D0E8", "#2F5E94"),
        limits = c(0, max(df_n$val)),
        name = "Count",
        guide = guide_colorbar(
          display = "rectangles",
          barwidth = unit(22, "mm"),
          barheight = unit(2.8, "mm"),
          title.position = "left",
          title.vjust = 0.85
        )
      ) +
      scale_x_discrete(expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0)) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 8) +
      theme(
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "#333333", linewidth = 0.4),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7.5, color = "#111111"),
        axis.text.y = element_text(size = 7.5, color = "#111111"),
        legend.position = "bottom",
        legend.title = element_text(size = 7.5, face = "bold", color = "#111111"),
        legend.text = element_text(size = 7.5, color = "#222222"),
        legend.margin = margin(-2, 0, 0, 0),
        plot.margin = margin(1, 1, 2, 2)
      )

    p_right_n <- ggplot(out_n, aes(x = sum_val, y = sender)) +
      geom_col(fill = "#2F5E94", color = "#1C3B60", linewidth = 0.22, width = 0.72) +
      scale_x_continuous(
        limits = c(0, max_out_n * 1.05),
        breaks = c(0, max_out_n),
        labels = c("0", as.character(round(max_out_n))),
        position = "top",
        expand = expansion(mult = c(0, 0))
      ) +
      labs(x = NULL, y = NULL) +
      theme_classic(base_size = 8) +
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.35, color = "#333333"),
        axis.line.x.top = element_line(linewidth = 0.35, color = "#333333"),
        axis.ticks.x.top = element_line(linewidth = 0.35, color = "#333333"),
        axis.text.x.top = element_text(size = 7.5, color = "#222222"),
        plot.margin = margin(1, 5, 2, 1)
      )

    
    df_w <- expand.grid(sender = groups, receiver = groups, stringsAsFactors = FALSE)
    df_w$val <- as.numeric(w_mat[cbind(df_w$sender, df_w$receiver)])
    df_w$sender <- factor(df_w$sender, levels = row_levels)
    df_w$receiver <- factor(df_w$receiver, levels = col_levels)

    in_w <- data.frame(receiver = factor(groups, levels = col_levels), sum_val = as.numeric(colSums(w_mat)))
    out_w <- data.frame(sender = factor(groups, levels = row_levels), sum_val = as.numeric(rowSums(w_mat)))
    max_in_w <- max(in_w$sum_val)
    max_out_w <- max(out_w$sum_val)

    p_top_w <- ggplot(in_w, aes(x = receiver, y = sum_val)) +
      geom_col(fill = "#B85D3B", color = "#763820", linewidth = 0.22, width = 0.72) +
      scale_y_continuous(
        limits = c(0, max_in_w * 1.05),
        breaks = c(0, max_in_w),
        labels = c("0", sprintf("%.1f", max_in_w)),
        expand = expansion(mult = c(0, 0))
      ) +
      labs(title = "Weight", x = NULL, y = NULL) +
      theme_classic(base_size = 8) +
      theme(
        plot.title = element_text(size = 8.5, face = "bold", hjust = 0.5, color = "#111111", margin = margin(b = 2)),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_line(linewidth = 0.35, color = "#333333"),
        axis.line.y = element_line(linewidth = 0.35, color = "#333333"),
        axis.ticks.y = element_line(linewidth = 0.35, color = "#333333"),
        axis.text.y = element_text(size = 7.5, color = "#222222"),
        plot.margin = margin(2, 1, 1, 4)
      )

    p_hm_w <- ggplot(df_w, aes(x = receiver, y = sender, fill = val)) +
      geom_tile(color = "#E6E6E6", linewidth = 0.25) +
      scale_fill_gradientn(
        colors = c("#FFFFFF", "#EBC7B3", "#B85D3B"),
        limits = c(0, max(df_w$val)),
        name = "Weight",
        guide = guide_colorbar(
          display = "rectangles",
          barwidth = unit(22, "mm"),
          barheight = unit(2.8, "mm"),
          title.position = "left",
          title.vjust = 0.85
        )
      ) +
      scale_x_discrete(expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0)) +
      labs(x = NULL, y = NULL) +
      theme_minimal(base_size = 8) +
      theme(
        panel.grid = element_blank(),
        panel.border = element_rect(fill = NA, color = "#333333", linewidth = 0.4),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 7.5, color = "#111111"),
        axis.text.y = element_blank(),
        legend.position = "bottom",
        legend.title = element_text(size = 7.5, face = "bold", color = "#111111"),
        legend.text = element_text(size = 7.5, color = "#222222"),
        legend.margin = margin(-2, 0, 0, 0),
        plot.margin = margin(1, 1, 2, 4)
      )

    p_right_w <- ggplot(out_w, aes(x = sum_val, y = sender)) +
      geom_col(fill = "#B85D3B", color = "#763820", linewidth = 0.22, width = 0.72) +
      scale_x_continuous(
        limits = c(0, max_out_w * 1.05),
        breaks = c(0, max_out_w),
        labels = c("0", sprintf("%.1f", max_out_w)),
        position = "top",
        expand = expansion(mult = c(0, 0))
      ) +
      labs(x = NULL, y = NULL) +
      theme_classic(base_size = 8) +
      theme(
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_line(linewidth = 0.35, color = "#333333"),
        axis.line.x.top = element_line(linewidth = 0.35, color = "#333333"),
        axis.ticks.x.top = element_line(linewidth = 0.35, color = "#333333"),
        axis.text.x.top = element_text(size = 7.5, color = "#222222"),
        plot.margin = margin(1, 8, 2, 1)
      )

    
    hm_design <- "
      A#D#
      BCFE
    "
    
    p_hm_comb <- p_top_n + p_hm_n + p_right_n + p_top_w + p_right_w + p_hm_w +
      plot_layout(
        design = hm_design,
        widths = c(1, 0.23, 1, 0.23),
        heights = c(0.22, 1)
      )

    ggsave(
      file.path(out_dir, paste0(stem, "_heatmap.pdf")),
      p_hm_comb,
      width = 5.71,
      height = 3.72,
      device = cairo_pdf,
      limitsize = FALSE
    )
    ggsave(
      file.path(out_dir, paste0(stem, "_heatmap.png")),
      p_hm_comb,
      width = 5.71,
      height = 3.72,
      dpi = 600,
      bg = "white",
      limitsize = FALSE
    )
    cat(sprintf("HM_OK %s edges=%d\n", stem, sum(n_mat)))
  }
}




if ("coarse" %in% scopes_to_run) {
  for (condition in c("Normal", "Tumor")) {
    edge_path <- file.path(input_dir, paste0("Fig7_", condition, "_coarse_filtered_edges.csv"))
    edge <- read.csv(edge_path, check.names = FALSE, stringsAsFactors = FALSE)
    expected_edges <- if (condition == "Normal") 1102L else 1626L
    stopifnot(
      nrow(edge) == expected_edges,
      all(edge$pval < 0.05),
      all(edge$ligand_log2mean_min >= 0.1),
      all(edge$receptor_log2mean_min >= 0.1)
    )

    
    bubble_parts <- list()
    lr_order_map <- list()
    for (dir_tag in c("myeloid sends", "myeloid receives")) {
      if (dir_tag == "myeloid sends") {
        sub_e <- edge[edge$source == "myeloid" & edge$target != "myeloid", , drop = FALSE]
        sub_e$partner_tmp <- sub_e$target
      } else {
        sub_e <- edge[edge$target == "myeloid" & edge$source != "myeloid", , drop = FALSE]
        sub_e$partner_tmp <- sub_e$source
      }
      ord_idx <- order(-sub_e$prob, sub_e$pval, sub_e$interaction_name_2, sub_e$partner_tmp)
      sub_e <- sub_e[ord_idx, , drop = FALSE]

      top_lr_vec <- character(0)
      top_prob_vec <- numeric(0)
      for (pt in coarse_partners) {
        hit <- which(sub_e$partner_tmp == pt)
        if (length(hit) > 0L) {
          top_lr_vec <- c(top_lr_vec, sub_e$interaction_name_2[hit[1]])
          top_prob_vec <- c(top_prob_vec, sub_e$prob[hit[1]])
        }
      }
      top_ord <- order(-top_prob_vec, top_lr_vec)
      chosen_lrs <- unique(top_lr_vec[top_ord])

      all_lrs_ordered <- unique(sub_e$interaction_name_2)
      for (lr_cand in all_lrs_ordered) {
        if (length(chosen_lrs) >= 14L) {
          break
        }
        if (!(lr_cand %in% chosen_lrs)) {
          chosen_lrs <- c(chosen_lrs, lr_cand)
        }
      }

      sel_e <- sub_e[sub_e$interaction_name_2 %in% chosen_lrs, , drop = FALSE]
      
      stopifnot(setequal(unique(sel_e$partner_tmp), coarse_partners))

      
      lr_max_p <- numeric(length(chosen_lrs))
      for (j in seq_along(chosen_lrs)) {
        lr_max_p[j] <- max(sel_e$prob[sel_e$interaction_name_2 == chosen_lrs[j]])
      }
      chosen_lrs_sorted <- chosen_lrs[order(-lr_max_p, chosen_lrs)]
      lr_order_map[[dir_tag]] <- chosen_lrs_sorted

      sel_e$partner_tmp <- NULL
      sel_e$direction <- dir_tag
      sel_e$pair <- paste(sel_e$interaction_name_2, sel_e$source, sel_e$target, sep = " | ")
      bubble_parts[[length(bubble_parts) + 1L]] <- sel_e
    }

    bub_df <- do.call(rbind, bubble_parts)
    rownames(bub_df) <- NULL

    
    for (i in seq_len(nrow(bub_df))) {
      z <- edge[edge$source == bub_df$source[i] &
                edge$target == bub_df$target[i] &
                edge$interaction_name == bub_df$interaction_name[i], , drop = FALSE]
      stopifnot(nrow(z) >= 1L, any(abs(z$prob - bub_df$prob[i]) < 1e-12 & abs(z$pval - bub_df$pval[i]) < 1e-12))
    }

    bub_csv_name <- if (condition == "Normal") "12.Fig7_Normal_bubble_selected.csv" else "18.Fig7_Tumor_bubble_selected.csv"
    write.csv(bub_df, file.path(out_dir, bub_csv_name), row.names = FALSE)

    
    plot_df <- bub_df
    plot_df$partner <- ifelse(plot_df$direction == "myeloid sends", plot_df$target, plot_df$source)
    plot_df$partner <- factor(plot_df$partner, levels = coarse_partners)
    plot_df$panel <- ifelse(
      plot_df$direction == "myeloid sends",
      "Myeloid sends (myeloid \u2192 target)",
      "Myeloid receives (source \u2192 myeloid)"
    )
    plot_df$panel <- factor(
      plot_df$panel,
      levels = c("Myeloid sends (myeloid \u2192 target)", "Myeloid receives (source \u2192 myeloid)")
    )

    
    df_send <- plot_df[plot_df$direction == "myeloid sends", , drop = FALSE]
    df_recv <- plot_df[plot_df$direction == "myeloid receives", , drop = FALSE]
    df_send$lr_fac <- factor(df_send$interaction_name_2, levels = rev(lr_order_map[["myeloid sends"]]))
    df_recv$lr_fac <- factor(df_recv$interaction_name_2, levels = rev(lr_order_map[["myeloid receives"]]))
    df_send$panel_lab <- "Myeloid sends (myeloid \u2192 target)"
    df_recv$panel_lab <- "Myeloid receives (source \u2192 myeloid)"

    p_max_global <- max(plot_df$prob)
    p_min_global <- 0
    prob_breaks <- c(0.02, 0.08, 0.18)
    prob_breaks <- prob_breaks[prob_breaks <= p_max_global]
    has_mid_p <- any(plot_df$pval > 0.01)

    p_send <- ggplot(df_send, aes(x = partner, y = lr_fac)) +
      geom_point(
        aes(size = prob, fill = prob),
        shape = 21,
        color = "#1F2933",
        stroke = 0.25
      ) +
      facet_wrap(~ panel_lab) +
      scale_x_discrete(limits = coarse_partners, drop = FALSE) +
      scale_fill_gradientn(
        colors = c("#EEF4FA", "#9BC2E0", "#3B74A8", "#13294B"),
        limits = c(p_min_global, p_max_global),
        trans = "sqrt",
        breaks = prob_breaks,
        labels = sprintf("%.2f", prob_breaks),
        name = "Commun. prob.",
        guide = guide_colorbar(
          display = "rectangles",
          barwidth = unit(28, "mm"),
          barheight = unit(2.8, "mm"),
          title.position = "left",
          title.vjust = 0.85,
          order = 1
        )
      ) +
      scale_size_continuous(
        limits = c(p_min_global, p_max_global),
        trans = "sqrt",
        breaks = prob_breaks,
        labels = sprintf("%.2f", prob_breaks),
        range = c(1.5, 4.7),
        name = "Size",
        guide = guide_legend(nrow = 1, title.position = "left", order = 2)
      ) +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = 8) +
      theme(
        strip.background = element_rect(fill = "#F4F6F9", color = "#333333", linewidth = 0.45),
        strip.text = element_text(size = 8.2, face = "bold", color = "#111111", margin = margin(2.5, 4, 2.5, 4)),
        panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.28),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "#333333", linewidth = 0.45),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 7.6, color = "#111111"),
        plot.margin = margin(2, 5, 2, 4)
      )

    p_recv <- ggplot(df_recv, aes(x = partner, y = lr_fac)) +
      geom_point(
        aes(size = prob, fill = prob),
        shape = 21,
        color = "#1F2933",
        stroke = 0.25
      ) +
      facet_wrap(~ panel_lab) +
      scale_x_discrete(limits = coarse_partners, drop = FALSE) +
      scale_fill_gradientn(
        colors = c("#EEF4FA", "#9BC2E0", "#3B74A8", "#13294B"),
        limits = c(p_min_global, p_max_global),
        trans = "sqrt",
        breaks = prob_breaks,
        labels = sprintf("%.2f", prob_breaks),
        name = "Commun. prob.",
        guide = guide_colorbar(
          display = "rectangles",
          barwidth = unit(28, "mm"),
          barheight = unit(2.8, "mm"),
          title.position = "left",
          title.vjust = 0.85,
          order = 1
        )
      ) +
      scale_size_continuous(
        limits = c(p_min_global, p_max_global),
        trans = "sqrt",
        breaks = prob_breaks,
        labels = sprintf("%.2f", prob_breaks),
        range = c(1.5, 4.7),
        name = "Size",
        guide = guide_legend(nrow = 1, title.position = "left", order = 2)
      ) +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = 8) +
      theme(
        strip.background = element_rect(fill = "#F4F6F9", color = "#333333", linewidth = 0.45),
        strip.text = element_text(size = 8.2, face = "bold", color = "#111111", margin = margin(2.5, 4, 2.5, 4)),
        panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.28),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(color = "#333333", linewidth = 0.45),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8.0, color = "#111111"),
        axis.text.y = element_text(size = 7.6, color = "#111111"),
        plot.margin = margin(2, 5, 4, 4)
      )

    p_bub_comb <- (p_send / p_recv) +
      plot_layout(heights = c(1, 1), guides = "collect") &
      theme(
        legend.position = "top",
        legend.justification = "center",
        legend.box = "horizontal",
        legend.spacing.x = unit(5, "mm"),
        legend.title = element_text(size = 7.8, face = "bold", color = "#111111"),
        legend.text = element_text(size = 7.5, color = "#222222"),
        legend.margin = margin(2, 0, 2, 0)
      )
    ggsave(
      file.path(out_dir, paste0("Fig7_", condition, "_bubble.pdf")),
      p_bub_comb,
      width = 5.71,
      height = 6.20,
      device = cairo_pdf,
      limitsize = FALSE
    )
    ggsave(
      file.path(out_dir, paste0("Fig7_", condition, "_bubble.png")),
      p_bub_comb,
      width = 5.71,
      height = 6.20,
      dpi = 600,
      bg = "white",
      limitsize = FALSE
    )
    cat(sprintf("BUBBLE_OK %s rows=%d p_gt_001=%s\n", condition, nrow(bub_df), as.character(has_mid_p)))
  }
}
