"""Draw the four-panel manuscript Figure 3 from the Figshare source rows."""
from io import BytesIO

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from PIL import Image


PROGRAMS = ('resident_associated', 'inflammatory')
COLORS = ('#287F8E', '#B45B41')
INK = '#25323B'
ZERO = '#BBC5CA'
WIDTH, HEIGHT = 170, 115  # mm


def panel(fig, letter, title, x, y, box_width, box_height, left, bottom=12, top=10, right=4):
    fig.text((x + 1) / WIDTH, 1 - (y + 1) / HEIGHT, letter,
             fontsize=11, weight='bold', va='top')
    fig.text((x + 6) / WIDTH, 1 - (y + 1.1) / HEIGHT, title, fontsize=8.5, va='top')
    return fig.add_axes([(x + left) / WIDTH, 1 - (y + box_height - bottom) / HEIGHT,
                         (box_width - left - right) / WIDTH, (box_height - top - bottom) / HEIGHT])


def forest(ax, labels, xlim):
    ax.set(yticks=range(len(labels)), yticklabels=labels, ylim=(len(labels) - .55, -.55),
           xlim=xlim, xlabel='Partial correlation')
    ax.axvline(0, color=ZERO, lw=.55, ls='--', zorder=0)
    ax.tick_params(axis='y', length=0, pad=3)
    ax.tick_params(axis='x', length=2.5, pad=2)
    ax.spines['left'].set_visible(False)


def interval(ax, position, row, color, marker, opened, vertical=False):
    estimate, low, high = row[['estimate', 'ci_low', 'ci_high']]
    if not (np.isfinite([low, estimate, high]).all() and low <= estimate <= high):
        raise ValueError(f'Invalid interval in {row.name}')
    if vertical:
        ax.plot([position, position], [low, high], color=color, lw=.85)
        x, y = position, estimate
    else:
        ax.plot([low, high], [position, position], color=color, lw=.85, zorder=2)
        x, y = estimate, position
    ax.plot(x, y, marker=marker, ms=3.8, mec=color, mfc='white' if opened else color,
            mew=1.0 if vertical else .85, ls='', zorder=2 if vertical else 3)
    if vertical:
        lo, hi = ax.get_ylim()
        ax.set_ylim(min(lo, low - .025), max(hi, high + .025))
    else:
        lo, hi = ax.get_xlim()
        ax.set_xlim(min(lo, low - .02), max(hi, high + .02))


def handles(marker, labels):
    return [Line2D([], [], color=INK, marker=marker, mfc='white' if i else INK,
                   ls='', ms=3.8, label=label) for i, label in enumerate(labels)]


def build_figure(source):
    columns = ['Figure panel', 'donor_id', 'study_id', 'effect', 'estimate', 'ci_low',
               'ci_high', 'endpoint', 'program', 'target', 'cohort', 'n_units', 'n_patients']
    frame = pd.read_csv(source, usecols=columns).groupby('Figure panel')
    a, b, c, d = [frame.get_group('Figure_3' + letter) for letter in 'ABCD']
    matched = a[a.donor_id.notna()]
    summaries = a[a.donor_id.isna()].set_index(['program', 'endpoint'], verify_integrity=True)
    higher = b.set_index(['program', 'endpoint'], verify_integrity=True)
    additional = c.set_index(['target', 'endpoint'], verify_integrity=True)
    replication = d.set_index(['program', 'endpoint', 'cohort'], verify_integrity=True)

    fig = plt.figure(figsize=(WIDTH / 25.4, HEIGHT / 25.4))
    ax = panel(fig, 'A', 'Matched cells: patient differences', 1, 0, 82, 51, 17, right=29)
    counts = [int(summaries.loc[(program, 'legacy_HLAII'), 'n_units']) for program in PROGRAMS]
    ax.axhline(0, color=ZERO, lw=.55, ls='--')
    ax.set(xticks=[0, 1], xticklabels=[f'FOLR2-related\n({counts[0]})', f'Inflam.\n({counts[1]})'],
           ylabel='HLA-II rank difference', xlim=(-.4, 1.4))
    for i, program in enumerate(PROGRAMS):
        rows = matched[matched.program == program].sort_values(['study_id', 'donor_id'])
        if rows.donor_id.nunique() != len(rows) or len(rows) != counts[i]:
            raise ValueError(f'Matched patient counts disagree for {program}')
        jitter = np.random.default_rng(20260910).uniform(-.13, .13, len(rows))
        ax.scatter(i + jitter, rows.effect, s=9, color=COLORS[i], alpha=.6, lw=0)

    inset = fig.add_axes([57 / WIDTH, 1 - 38 / HEIGHT, 23 / WIDTH, 23 / HEIGHT])
    inset.axhline(0, color=ZERO, lw=.5, ls='--')
    inset.set(xticks=[0, 1], xticklabels=['FOLR2-\nrelated', 'Inflam.'], xlim=(-.5, 1.5))
    fig.text(57 / WIDTH, 1 - 6 / HEIGHT, 'Equal-study\nsummary', fontsize=8, va='top')
    fig.legend(handles=handles('D', ['HLA-II', 'DR']), loc='upper left',
               bbox_to_anchor=(57 / WIDTH, 1 - 49 / HEIGHT), ncol=2, frameon=False,
               borderaxespad=0, handlelength=.8, handletextpad=.3, columnspacing=.8)
    endpoints = [('legacy_HLAII', -.12), ('DR', .12)]
    for i, program in enumerate(PROGRAMS):
        for endpoint, offset in endpoints:
            interval(inset, i + offset, summaries.loc[(program, endpoint)], COLORS[i],
                     'D', endpoint == 'DR', vertical=True)
    ymin = min(ax.get_ylim()[0], inset.get_ylim()[0])
    ymax = max(ax.get_ylim()[1], inset.get_ylim()[1])
    ax.set_ylim(ymin, ymax)
    inset.set_ylim(ymin, ymax)
    inset.set_yticks([-.2, 0, .2], labels=['−0.2', '0', '0.2'])
    inset.yaxis.tick_right()
    inset.tick_params(axis='y', pad=2)

    n_high = int(b.n_units.unique().item())
    ax = panel(fig, 'B', f'Higher-SPP1 range · {n_high} patients', 86, 0, 83, 51, 30)
    forest(ax, ['FOLR2-related', 'Inflammatory'], (-.5, .65))
    for i, program in enumerate(PROGRAMS):
        for endpoint, offset in endpoints:
            interval(ax, i + offset, higher.loc[(program, endpoint)], COLORS[i], 'o', endpoint == 'DR')

    n_atlas = int(c.n_patients.unique().item())
    ax = panel(fig, 'C', f'Additional Atlas · {n_atlas} patients', 1, 54, 82, 53, 29)
    forest(ax, ['SPP1', 'FOLR2-related', 'Inflammatory'], (-.6, .65))
    for i, target in enumerate(('SPP1', *PROGRAMS)):
        color = COLORS[0] if target == 'resident_associated' else COLORS[1]
        for endpoint, offset in endpoints:
            interval(ax, i + offset, additional.loc[(target, endpoint)], color, 'o', endpoint == 'DR')

    ax = panel(fig, 'D', 'Reprocessed resources: fully adjusted associations',
               86, 54, 83, 53, 42, bottom=15, top=13)
    forest(ax, ['FOLR2-related: HLA-II', 'FOLR2-related: DR', 'Inflam.: HLA-II', 'Inflam.: DR'],
           (-.5, .6))
    for i, program in enumerate(PROGRAMS):
        for j, endpoint in enumerate(('HLAII', 'DR')):
            for cohort, offset in [('GSE132465', -.13), ('GSE200997', .13)]:
                interval(ax, 2 * i + j + offset, replication.loc[(program, endpoint, cohort)],
                         COLORS[i], 's', cohort == 'GSE200997')
    fig.text(130 / WIDTH, 1 - 105 / HEIGHT, '■ GSE132465   □ GSE200997', fontsize=8, ha='center')
    fig.legend(handles=handles('o', ['Six-gene HLA-II (B–C)', 'DR (B–C)']), loc='lower center',
               bbox_to_anchor=(.51, 0), ncol=2, frameon=False, handletextpad=.4, columnspacing=1)
    return fig


def draw_figure3(source, output, dpi, preview):
    fonts = font_manager.FontProperties(family=['Arial', 'Liberation Sans', 'DejaVu Sans'])
    family = font_manager.FontProperties(fname=font_manager.findfont(fonts)).get_name()
    with mpl.rc_context(mpl.rcParamsDefault):
        mpl.rcParams.update({'font.family': family, 'font.size': 8, 'axes.labelsize': 8,
                             'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
                             'pdf.fonttype': 42, 'axes.linewidth': .55, 'axes.spines.top': False,
                             'axes.spines.right': False, 'axes.edgecolor': '#626E76',
                             'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK})
        fig = build_figure(source)
        try:
            if preview:
                fig.savefig(output / 'fig3.png', dpi=146)
                return
            pdf = output / 'Figure_3.pdf'
            fig.savefig(pdf, metadata={'CreationDate': None, 'ModDate': None})
            try:
                import pymupdf
            except ImportError:
                with BytesIO() as buffer:
                    fig.savefig(buffer, format='png', dpi=dpi)
                    with Image.open(buffer) as image:
                        # Match the PDF page extent; Agg rounds fractional pixels down.
                        size = tuple(np.ceil(fig.get_size_inches() * dpi).astype(int))
                        raster = Image.new('RGB', size, 'white')
                        raster.paste(image.convert('RGB'), (0, 0))
            else:
                with pymupdf.open(pdf) as document:
                    pix = document[0].get_pixmap(dpi=dpi, colorspace=pymupdf.csRGB, alpha=False)
                    raster = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
            raster.save(output / '05_Figure_3.tiff', dpi=(dpi, dpi), compression='tiff_lzw')
            print(f'Figure 3A–D drawn from {source.name} ({family}).', flush=True)
        finally:
            plt.close(fig)
