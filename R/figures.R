# Small SVG primitives keep the plots portable and their labels selectable.
ink <- "#142F47"
muted <- "#496276"
grid <- "#DAE4E9"
teal <- "#00756E"
plum <- "#833E83"
arm_colors <- c(teal, plum)
arm_names <- c("D-penicillamine", "Placebo")

label <- function(x, y, s, size = 19, col = ink, weight = 400, align = "start") {
  sprintf(paste0('<text x="%g" y="%g" fill="%s" font-size="%d" ',
                 'font-weight="%d" text-anchor="%s">%s</text>'),
          x, y, col, size, weight, align, s)
}

rule <- function(x1, y1, x2, y2, col = grid, width = 1, dash = "") {
  sprintf(paste0('<line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" ',
                 'stroke="%s" stroke-width="%g"%s/>'), x1, y1, x2, y2, col, width, dash)
}

panel <- function(height, title, desc, graphic) {
  c(sprintf(paste0('<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="%d" ',
                   'viewBox="0 0 1100 %d" role="img" aria-labelledby="title desc">'), height, height),
    sprintf('<title id="title">%s</title>', title),
    sprintf('<desc id="desc">%s</desc>', desc),
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    '<g font-family="Arial, Helvetica, sans-serif">',
    graphic, '</g>', '</svg>')
}

km_figure <- function(a) {
  ticks <- 0:a$horizon
  x <- function(t) 210 + 830 * t / a$horizon
  y <- function(p) 158 + (1 - p) * 660
  ys <- seq(.5, 1, by = .1)
  dash <- c("", ' stroke-dasharray="9 5"')
  bands <- lines <- legend <- risk <- NULL
  for (i in 1:2) {
    km <- a$arms[[i]]$km
    col <- arm_colors[i]
    ci <- summary(km, times = ticks)
    keep <- which(km$time <= a$horizon & km$n.event > 0)
    pos <- x(c(0, km$time[keep], a$horizon))
    # Pair every event time with the preceding and following values. Close
    # the band by retracing the upper staircase in reverse order.
    stairs <- function(p) {
      values <- c(1, p[keep])
      stopifnot(all(is.finite(values)), min(values) >= .5)
      sprintf("%.1f,%.1f", rep(pos, each = 2)[-c(1, 2 * length(pos))],
              rep(y(values), each = 2))
    }
    boundary <- c(stairs(km$lower), rev(stairs(km$upper)))
    bands <- c(bands, sprintf('<polygon points="%s" fill="%s" fill-opacity="0.10"/>',
                              paste(boundary, collapse = " "), col))
    cens <- which(km$n.censor > 0 & km$time <= a$horizon)
    cx <- x(km$time[cens])
    cy <- y(km$surv[cens])
    lines <- c(lines, sprintf(paste0('<polyline points="%s" stroke="%s" stroke-width="3.5" ',
                                    'stroke-linejoin="round" fill="none"%s/>'),
                              paste(stairs(km$surv), collapse = " "), col, dash[i]),
               rule(cx, cy - 5, cx, cy + 5, col, 1.8))
    left <- c(48, 595)[i]
    legend <- c(legend, rule(left, 115, left + 48, 115, col, 4, dash[i]),
                label(left + 64, 122, sprintf("%s   %.1f%% at five years", arm_names[i],
                                               100 * tail(ci$surv, 1)), 21, col, 700))
    row <- 574 + 32 * i
    risk <- c(risk, label(42, row, arm_names[i], 18, col, 700),
              label(x(ticks), row, ci$n.risk, 19, ink, 400, "middle"))
  }

  panel(710, "Transplant-free survival by randomized group",
        "Kaplan-Meier estimates with 95% confidence bands. The two groups finish near 67% at year five.",
        c(label(42, 41, "01   /   KAPLAN-MEIER", 16, teal, 700),
          label(1058, 41, "MAYO PBC TRIAL", 16, muted, 700, "end"),
          label(42, 82, "Probability of being alive without a transplant", 32, ink, 700),
          legend,
          rule(x(0), y(ys), x(5), y(ys)), rule(x(ticks), y(1), x(ticks), y(.5)),
          label(186, y(ys) + 6, sprintf("%.0f%%", 100 * ys), 18, muted, 400, "end"),
          bands, lines,
          label(x(ticks), 518, ticks, 18, muted, 400, "middle"),
          label(x(2.5), 549, "Years since registration", 19, ink, 400, "middle"),
          rule(42, 562, 1058, 562),
          label(42, 585, "NUMBER AT RISK", 15, muted, 700), risk,
          rule(42, 654, 1058, 654),
          label(42, 686, "Shading: pointwise 95% confidence intervals. Short ticks: censoring. Vertical axis starts at 50%.",
                18, muted)))
}

cox_figure <- function(a) {
  z <- cox_rows(a)
  x <- function(hr) 385 + 355 * log10(hr / .2)
  marks <- c(.25, .5, 1, 2)
  rows <- c(170, 268, 321, 374, 427, 530)
  colors <- ifelse(z$term == z$term[1], teal, "#405C80")
  stopifnot(nrow(z) == length(rows), min(z$lower) > .2, max(z$upper) < 2.5)
  panel(660, "Hazard ratios by endpoint and adjustment",
        "All three treatment confidence intervals span one. Baseline covariates are shown in the adjusted composite model.",
        c(label(42, 41, "02   /   COX REGRESSION", 16, teal, 700),
          label(42, 82, "Hazard ratios over the full follow-up", 32, ink, 700),
          label(1050, 82, "HR  (95% CI)", 19, muted, 700, "end"),
          label(1058, 41, "MAYO PBC TRIAL", 16, muted, 700, "end"),
          rule(x(marks), 141, x(marks), 454), rule(x(marks), 501, x(marks), 564),
          rule(x(1), c(141, 501), x(1), c(454, 564), muted, 2, ' stroke-dasharray="6 5"'),
          label(42, c(126, 224, 486),
                c("DEATH OR TRANSPLANT    /    UNADJUSTED",
                  "DEATH OR TRANSPLANT    /    ADJUSTED",
                  "DEATH BEFORE TRANSPLANT    /    CAUSE-SPECIFIC, UNADJUSTED"),
                16, teal, 700),
          rule(42, c(194, 454), 1058, c(194, 454)),
          label(42, rows + 7, z$term, 20),
          rule(x(z$lower), rows, x(z$upper), rows, colors, 3.5),
          rule(x(z$lower), rows - 7, x(z$lower), rows + 7, colors, 2),
          rule(x(z$upper), rows - 7, x(z$upper), rows + 7, colors, 2),
          sprintf('<circle cx="%.2f" cy="%g" r="8" fill="%s"/>', x(z$hr), rows, colors),
          label(1050, rows + 7, sprintf("%.2f  (%.2f to %.2f)", z$hr, z$lower, z$upper),
                20, ink, 700, "end"),
          label(x(marks), 582, marks, 18, muted, 400, "middle"),
          label(42, 582, "Hazard ratio (log scale)", 18, muted),
          rule(42, 604, 1058, 604),
          label(42, 637, "The dashed line marks equal hazards. Baseline associations are not treatment effects.", 18, muted)))
}
