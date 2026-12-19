"""
gfp mRNA, GFP protein and growth through induction, three lineages.

# Figure 1B

Three tracks against time since induction, in hours (growth rate smoothed as
every paper trace is, see gfp_paper_data.GROWTH_TRACE_SMOOTH_STEPS), for the
showcase design (nearest SHOWCASE_PROTEOME_SHARE). Three GFP lineages are
drawn: the representative lineage in dark green, and the lineages at the
10th and 90th percentile of window-mean relative growth among survivors in
light green. The no-GFP control is its median and 10th-90th percentile band
across lineages (growth only; the control has no gfp).

Time axis: each lineage is on its own clock, Main.time in hours since the
first time step of generation NEW_GENE_INDUCTION_GEN in that lineage (0 at
induction, negative before it; the dashed line). Within each cycle the
series are averaged over N_POINTS equal fractions and drawn at each
fraction's mean time, so slower lineages run further to the right: that
spread after induction is the burden. The control band is built on the
control's own clock: each control lineage is interpolated onto a common time
grid (CONTROL_GRID_H) and the median and percentiles are taken across
lineages wherever at least half of them still have data.

The representative lineage (gfp_paper_data.representative_seed) is the
surviving lineage whose window-mean growth, relative to its seed-matched
control, is closest to the median of all surviving lineages: typical rather
than chosen by eye. It is recorded in the sidecar, and 6A shows the same one.
The 10th and 90th percentile lineages are the surviving lineages nearest
those percentiles of the same quantity; all three seeds are in the sidecar.

Divergence test (fixed before the data, see gfp_paper_style.paired_divergence):
per generation, each seed's cycle growth with GFP minus the same seed's
control, tested against zero across seeds (paired t-test), Holm-corrected
across the generations. It is not drawn here (it is shown in 1E); the first
sustained generation and the adjusted p-values are in the sidecar.

Two versions while decision D4 is open:
	growth rate     instantaneous growth rate (1/h) track (plain name)
	doubling time   per-cycle doubling time (min) as a step across each
	                cycle's time span, and the divergence test run on
	                doubling time (suffix DOUBLING_TIME_PART)
"""

import warnings

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from models.ecoli.analysis import variantAnalysisPlot
from wholecell.analysis import gfp_paper_constants as C
from wholecell.analysis import gfp_paper_data
from wholecell.analysis import gfp_paper_style as style

N_POINTS = 40
SERIES = ('gfp_mrna', 'gfp_protein', 'growth_rate')
REPRESENTATIVE = style.GFP_RAMP[3]
OTHERS = style.GFP_RAMP[1]
PERCENTILES = (10, 90)          # the two extra lineages, by relative growth
CONTROL_GRID_H = 0.02           # common time grid step for the control band
CONTROL_MIN_FRACTION = 0.5      # band only where this share of lineages remain
CONTROL_BAND_ALPHA = 0.15
CONTROL_MEDIAN_WIDTH = 1.2


class Plot(variantAnalysisPlot.VariantAnalysisPlot):
	def do_plot(self, inputDir, plotOutDir, plotOutFileName, simDataFile,
			validationDataFile, metadata):
		data = gfp_paper_data.load(inputDir, simDataFile, metadata,
			plotOutDir, self.cpus)
		showcase = gfp_paper_data.nearest_design(data.designs,
			C.SHOWCASE_PROTEOME_SHARE)
		design = int(showcase['variant'])
		control = gfp_paper_data.CONTROL_VARIANT
		traces = gfp_paper_data.cycle_traces(data, [control, design],
			plotOutDir, self.cpus, n_points=N_POINTS, series=SERIES)
		traces = gfp_paper_data.hours_since_induction(traces)
		representative = gfp_paper_data.representative_seed(data.lineages,
			design)
		chosen = self._chosen_lineages(data.lineages, design, representative)

		for part, column, ylabel in (
				(None, 'growth_rate_per_h', 'growth rate\n(1/h)'),
				(C.DOUBLING_TIME_PART, 'doubling_time_min',
					'doubling time\n(min)')):
			test = self._divergence(data, design, column)
			self._version(data, traces, design, representative, chosen, part,
				column, ylabel, test, showcase, inputDir, plotOutDir,
				simDataFile)

	@staticmethod
	def _chosen_lineages(lineages, design, representative):
		"""
		[(label, seed, relative growth)] for the representative lineage and
		the surviving lineages nearest the PERCENTILES of window-mean
		relative growth, each seed used once.
		"""
		alive = lineages[(lineages['variant'] == design)
			& lineages['survived']
			& np.isfinite(lineages['relative_growth_rate'])]
		values = alive.set_index('seed')['relative_growth_rate']
		chosen = [('representative', representative,
			float(values.get(representative, np.nan)))]
		used = {representative}
		for q in PERCENTILES:
			if values.empty:
				break
			target = float(np.percentile(values.values, q))
			left = values[~values.index.isin(used)]
			if left.empty:
				break
			seed = int((left - target).abs().idxmin())
			used.add(seed)
			chosen.append(('p%d' % q, seed, float(values[seed])))
		return chosen

	@staticmethod
	def _divergence(data, design, column):
		"""Paired per-generation test of design against control, by seed."""
		cycles = data.cycles[data.cycles['divided']]
		control = cycles[cycles['variant'] == gfp_paper_data.CONTROL_VARIANT
			].pivot_table(index='seed', columns='generation', values=column)
		treated = cycles[cycles['variant'] == design].pivot_table(
			index='seed', columns='generation', values=column)
		seeds = sorted(set(control.index) & set(treated.index))
		generations = list(range(C.N_GENERATIONS))
		control = control.reindex(index=seeds, columns=generations)
		treated = treated.reindex(index=seeds, columns=generations)
		if len(seeds) < 2:
			return None
		return style.paired_divergence(treated.values, control.values)

	@staticmethod
	def _control_band(curves):
		"""
		Median and 10th/90th percentiles across lineages on a common grid.

		Args:
			curves: [(x, y)] per lineage, x increasing (hours)

		Returns:
			(grid, p10, p50, p90), NaN where fewer than CONTROL_MIN_FRACTION
			of the lineages have data
		"""
		curves = [(x, y) for x, y in curves if len(x) > 1]
		if not curves:
			return (np.array([]),) * 4
		lo = min(x[0] for x, _ in curves)
		hi = max(x[-1] for x, _ in curves)
		grid = np.arange(lo, hi + CONTROL_GRID_H / 2, CONTROL_GRID_H)
		stack = np.full((len(curves), grid.size), np.nan)
		for i, (x, y) in enumerate(curves):
			ok = np.isfinite(y)
			if ok.sum() > 1:
				stack[i] = np.interp(grid, x[ok], y[ok], left=np.nan,
					right=np.nan)
		enough = np.isfinite(stack).sum(axis=0) >= max(
			2, CONTROL_MIN_FRACTION * len(curves))
		with warnings.catch_warnings():
			# All-NaN grid columns (past the last lineage) are expected.
			warnings.simplefilter('ignore', RuntimeWarning)
			p10, p50, p90 = np.nanpercentile(stack, [10, 50, 90], axis=0)
		for p in (p10, p50, p90):
			p[~enough] = np.nan
		return grid, p10, p50, p90

	@staticmethod
	def _draw_band(ax, grid, p10, p50, p90):
		ax.fill_between(grid, p10, p90, color=style.COLORS['control'],
			alpha=CONTROL_BAND_ALPHA, linewidth=0, zorder=1)
		ax.plot(grid, p50, color=style.COLORS['control'],
			linewidth=CONTROL_MEDIAN_WIDTH, zorder=2)

	@staticmethod
	def _version(data, traces, design, representative, chosen, part, column,
			ylabel, test, showcase, inputDir, plotOutDir, simDataFile):
		control_id = gfp_paper_data.CONTROL_VARIANT
		style.apply()
		fig, axes = plt.subplots(3, 1, sharex=True, figsize=style.panel_size(
			'double', 0.62))
		tracks = (('gfp_mrna', 'GFP mRNA\n(copies)', False),
			('gfp_protein', 'GFP protein\n(copies)', False),
			('growth', ylabel, True))
		design_traces = traces[traces['variant'] == design]
		control_traces = traces[traces['variant'] == control_id]
		seeds = [seed for _, seed, _ in chosen]
		x_max = -np.inf
		for ax, (name, label, band) in zip(axes, tracks):
			if name == 'growth' and part is not None:
				x_max = max(x_max, Plot._doubling_steps(ax, data, traces,
					design, representative, seeds))
			else:
				series = 'growth_rate' if name == 'growth' else name
				if band:
					curves = [(g['t_h'].values, g[series].values)
						for _, g in control_traces.sort_values('t_h')
						.groupby('seed')]
					Plot._draw_band(ax, *Plot._control_band(curves))
				for seed in seeds:
					group = design_traces[design_traces['seed'] == seed
						].sort_values('t_h')
					is_rep = seed == representative
					ax.plot(group['t_h'], group[series], color=REPRESENTATIVE
						if is_rep else OTHERS, linewidth=1.0 if is_rep else 0.7,
						zorder=4 if is_rep else 3)
					if len(group):
						x_max = max(x_max, float(group['t_h'].max()))
			ax.axvline(0, color=style.INK_MUTED, linestyle=(0, (4, 3)),
				linewidth=0.8, zorder=0)
			ax.set_ylim(bottom=0)
			# Horizontal, as in 6A: the tracks are too short for a rotated
			# label at print size.
			ax.set_ylabel(label, rotation=0, ha='right', va='center')
			if name == 'gfp_protein':
				ax.yaxis.set_major_formatter(plt.FuncFormatter(
					lambda v, _: '%gM' % (v / 1e6) if v >= 1e6 else
					'{:,.0f}'.format(v)))
			elif name == 'gfp_mrna':
				ax.yaxis.set_major_formatter(plt.FuncFormatter(
					lambda v, _: '{:,.0f}'.format(v)))
		# Above the top axes, so it never sits on the traces.
		axes[0].annotate('induction', xy=(0, 1),
			xycoords=('data', 'axes fraction'), xytext=(0, 2),
			textcoords='offset points', ha='center', va='bottom',
			annotation_clip=False,
			fontsize=style.FONT_SIZES['annotation'], color=style.INK_MUTED)
		x_min = float(traces['t_h'].min()) if len(traces) else 0.0
		if np.isfinite(x_max):
			axes[-1].set_xlim(x_min, x_max)
		axes[-1].set_xlabel('time since induction (h)')
		style.legend_below(fig, [
			Line2D([], [], color=REPRESENTATIVE, label='GFP, representative'),
			Line2D([], [], color=OTHERS,
				label='GFP, 10th and 90th percentile'),
			(Patch(facecolor=style.COLORS['control'],
				alpha=CONTROL_BAND_ALPHA * 2, linewidth=0),
				Line2D([], [], color=style.COLORS['control'],
				linewidth=CONTROL_MEDIAN_WIDTH))],
			ncol=3, labels=['GFP, representative',
			'GFP, 10th and 90th percentile',
			'no GFP, median and 10th-90th percentile'])

		if test is None:
			test_note = 'Divergence test not run: fewer than 2 seed pairs.'
		else:
			test_note = ('Divergence on %s (not drawn; shown in 1E): first'
				' sustained generation %s; Holm-adjusted p per generation: %s.'
				% (column, test['first_sustained'], ', '.join('%d:%.2g'
				% (g, p) for g, p in enumerate(test['p_adjusted']))))
		lineage_note = '; '.join('%s seed %s (relative growth %.3f)'
			% (label, seed, value) for label, seed, value in chosen)
		n_control = int(control_traces['seed'].nunique())
		style.save_panel(fig, plotOutDir, style.panel_name(__file__, part),
			script=__file__, batch=inputDir, sim_data_path=simDataFile,
			n=len(seeds),
			notes='Showcase = variant %d (GFP %.3f of proteome). GFP lineages'
				' plotted (window-mean growth relative to seed-matched'
				' control, among survivors): %s. Control band: %d lineages on'
				' a %.2f h grid, drawn where at least %d%% have data. x = hours'
				' since the first time step of generation %d per lineage;'
				' %d within-cycle bins at their mean Main.time. %s'
				% (design, showcase['gfp_proteome_share'], lineage_note,
				n_control, CONTROL_GRID_H, 100 * CONTROL_MIN_FRACTION,
				C.NEW_GENE_INDUCTION_GEN, N_POINTS, test_note),
			representative={'variant': design, 'seed': representative},
			**data.provenance([control_id, design]))

	@staticmethod
	def _doubling_steps(ax, data, traces, design, representative, seeds):
		"""
		Per-cycle doubling time, a flat step across each cycle's time span
		(hours since induction, per lineage). Returns the largest x drawn.
		"""
		spans = traces.groupby(['variant', 'seed', 'generation'])[
			['cycle_start_h', 'cycle_end_h']].first()
		cycles = data.cycles[data.cycles['divided']].join(spans,
			on=['variant', 'seed', 'generation'], how='inner')

		def steps(group):
			group = group.sort_values('generation')
			x = np.append(group['cycle_start_h'].values,
				group['cycle_end_h'].values[-1])
			y = np.append(group['doubling_time_min'].values,
				group['doubling_time_min'].values[-1])
			return x, y

		control = cycles[cycles['variant'] == gfp_paper_data.CONTROL_VARIANT]
		curves = []
		for _, group in control.groupby('seed'):
			x, y = steps(group)
			# A step function sampled densely enough that interpolation on
			# the band grid keeps the steps square.
			xs = np.repeat(x, 2)[1:-1]
			ys = np.repeat(y[:-1], 2)
			curves.append((xs, ys))
		Plot._draw_band(ax, *Plot._control_band(curves))
		x_max = -np.inf
		treated = cycles[cycles['variant'] == design]
		for seed in seeds:
			group = treated[treated['seed'] == seed]
			if group.empty:
				continue
			x, y = steps(group)
			is_rep = seed == representative
			ax.step(x, y, where='post', color=REPRESENTATIVE if is_rep
				else OTHERS, linewidth=1.0 if is_rep else 0.7,
				zorder=4 if is_rep else 3)
			x_max = max(x_max, float(x[-1]))
		return x_max


if __name__ == '__main__':
	Plot().cli()
