# Recreate the documentation figure from the expected-rank formula.
# Run from the repository root. Requires ggplot2 and ragg for figure production;
# neither is a runtime dependency of CIBsurv.
schedules <- list(Ordinary = c(0, 0, 0, 8), Progressive = c(2, 2, 2, 2))
expected <- do.call(rbind, lapply(names(schedules), function(label) {
  risk <- rev(cumsum(rev(schedules[[label]] + 1)))
  data.frame(failure = seq_along(risk), schedule = label,
             percentile = 100 * (1 - cumprod(risk / (risk + 1))))
}))
stopifnot(isTRUE(all.equal(round(expected$percentile[1:4], 2), c(7.69, 15.38, 23.08, 30.77))),
          isTRUE(all.equal(round(expected$percentile[5:8], 2), c(7.69, 16.92, 28.79, 46.59))))

labels <- subset(expected, failure > 1)
labels$label_y <- labels$percentile + ifelse(labels$schedule == 'Ordinary', -2.6, 2.8)
labels$label <- sprintf('%.1f%%', labels$percentile)
colors <- c(Ordinary = '#225E7E', Progressive = '#AD4D24')
plot <- ggplot2::ggplot(expected, ggplot2::aes(failure, percentile, colour = schedule,
                                             linetype = schedule, group = schedule)) +
  ggplot2::geom_hline(yintercept = seq(0, 50, 10), colour = '#E3E9ED', linewidth = .35) +
  ggplot2::geom_line(linewidth = 1.15) +
  ggplot2::geom_point(size = 2.8, shape = 21, fill = 'white', stroke = 1.15) +
  ggplot2::geom_text(data = labels, ggplot2::aes(y = label_y, label = label),
                     show.legend = FALSE, size = 3.3, fontface = 'bold') +
  ggplot2::annotate('text', x = 1, y = 3.4, label = '7.7% both', colour = '#44515C', size = 3.1) +
  ggplot2::annotate('text', x = 4.24, y = 46.59, label = 'Progressive', colour = colors[['Progressive']],
                    hjust = 0, size = 3.6, fontface = 'bold') +
  ggplot2::annotate('text', x = 4.24, y = 30.77, label = 'Ordinary', colour = colors[['Ordinary']],
                    hjust = 0, size = 3.6, fontface = 'bold') +
  ggplot2::scale_colour_manual(values = colors) +
  ggplot2::scale_linetype_manual(values = c(Ordinary = 'solid', Progressive = '22')) +
  ggplot2::scale_x_continuous(breaks = 1:4, limits = c(.8, 5.25), expand = c(0, 0)) +
  ggplot2::scale_y_continuous(breaks = seq(0, 50, 10), labels = function(x) paste0(x, '%'),
                              limits = c(0, 55), expand = c(0, 0)) +
  ggplot2::labs(title = 'Withdrawal timing changes the observed percentiles',
                subtitle = 'Expected population percentile at each observed failure',
                x = 'Observed failure', y = 'Expected lifetime percentile',
                caption = '12 components  |  4 observed failures  |  Expectations under the fixed-plan model') +
  ggplot2::theme_minimal(base_size = 12, base_family = 'sans') +
  ggplot2::theme(legend.position = 'none', panel.grid = ggplot2::element_blank(),
                 axis.text = ggplot2::element_text(colour = '#384650'),
                 axis.title = ggplot2::element_text(colour = '#263742', face = 'bold', size = 10.5),
                 plot.title = ggplot2::element_text(face = 'bold', size = 15, colour = '#182D39'),
                 plot.subtitle = ggplot2::element_text(size = 10.5, colour = '#50616B', margin = ggplot2::margin(b = 10)),
                 plot.caption = ggplot2::element_text(hjust = 0, size = 8.5, colour = '#50616B', margin = ggplot2::margin(t = 12)),
                 plot.margin = ggplot2::margin(16, 20, 12, 16))
ragg::agg_png('docs/figures/expected-failure-percentiles.png', width = 7.8, height = 4.9, units = 'in', res = 300, background = 'white')
print(plot)
grDevices::dev.off()
