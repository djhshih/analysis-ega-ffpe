# %%
#!/usr/bin/env python
import polars as pl
import glob
import os
import sys
import numpy as np
from tqdm import tqdm
from scipy.spatial.distance import jensenshannon
import matplotlib.pyplot as plt
import seaborn as sns
from typing import Optional, Tuple, Callable

from dataclasses import dataclass
from pathlib import Path

## Local Dependencies
repo_root = Path("..").resolve()
sys.path.append(str(repo_root / "common-ffpe-snvf/python"))
from common import fdr_cut_pred, ct_filter, natural_sort_variants, snv_filter
from FFPEsig import ffpe_sig_unrepaired, correct_FFPE_profile
from mutation_signatures import annotate_variant_context, build_mutation_count_matrix, plot_sbs96_signature


# %% [markdown]
# ## Setup

# %% [markdown]
# ### Helper variables

# %%
## Dataset accession to name hash
dataset_names = {
	"PRJEB8754" : "ENA Betge15",
	"SRP044740" : "ENA SRP044740",
	"PRJEB44073" : "ENA Chong21",
	"SRP065941" : "ENA Oh15",
	"EGAD00001004066" : "EGA Bonnet18",
	"FFX" : "SEQC2 WES",
	"FFG" : "SEQC2 WGS",
	"vcf-tumor-only-eval" : "GDC TCGA"
}


# %% [markdown]
# ### Plotting Functions

# %%
## Functions
def js_div_violin(
	data: pl.DataFrame,
	x_col: str = "sample_type", 
	y_col: str = "js_divergence", 
	hue_col: Optional[str] = "sample_type", 
	x_label: str = "Sample Type",
	y_label: str = "Jensen-Shannon Divergence",
	title: str = "JS Divergence vs Ground Truth",
	rotate: Optional[int] = None, 
	file: Optional[str] = None,
	# Visual Customization Arguments
	figsize: Tuple[float, float] = (5, 5),
	cut: float = 0,
	palette: str = "muted",
	jitter: float = 0.3,
	point_size: float = 5,
	point_alpha: float = 0.3,
	point_color: str = "black"
) -> None:
	"""
	Generates a violin plot with an overlaid strip plot for JS Divergence.

	Parameters:
	-----------
	data : pl.DataFrame
		Input DataFrame containing the data to plot.
	x_col : str, default "sample_type"
		Column name for the x-axis (categorical).
	y_col : str, default "js_divergence"
		Column name for the y-axis (numerical).
	hue_col : str, optional, default "sample_type"
		Column name for color grouping. Set to None to disable hue nesting.
	x_label : str, default "Sample Type"
		Label for the x-axis.
	y_label : str, default "Jensen-Shannon Divergence"
		Label for the y-axis.
	title : str, default "JS Divergence vs Ground Truth"
		Main title of the plot.
	rotate : int, optional
		Degrees to rotate x-axis tick labels.
	file : str, optional
		Path to save the figure. If None, displays the plot.
	figsize : Tuple[float, float], default (5, 5)
		Width and height of the figure in inches.
	cut : float, default 0
		Distance, in units of bandwidth, to extend the density past the extreme 
		datapoints. Set to 0 to limit the violin range to the observed data range.
	palette : str, default "muted"
		Seaborn color palette name.
	jitter : float, default 0.3
		Amount of jitter (noise) to apply to the strip plot points along the categorical axis.
	point_size : float, default 5
		Radius of the strip plot points.
	point_alpha : float, default 0.3
		Transparency level of the strip plot points (0 to 1).
	point_color : str, default "black"
		Color of the strip plot points.
	"""
	
	# Set context only for this plot to avoid affecting global settings
	with sns.plotting_context("paper", font_scale=1.5), sns.axes_style("ticks"):
		
		# Initialize figure inside the context
		fig, ax = plt.subplots(figsize=figsize)
		
		# Violin Plot
		sns.violinplot(
			data=data, 
			x=x_col, 
			y=y_col, 
			hue=hue_col, 
			cut=cut, 
			legend=False,
			ax=ax,
			palette=palette
		)
		
		# Strip Plot (Points)
		sns.stripplot(
			data=data, 
			x=x_col, 
			y=y_col, 
			jitter=jitter, 
			size=point_size,
			color=point_color, 
			alpha=point_alpha, 
			ax=ax
		)
		
		# Set labels using the Axes object
		ax.set_xlabel(x_label)
		ax.set_ylabel(y_label)
		ax.set_title(title, pad=20)
		
		# Handle Rotation
		if rotate is not None:
			# FixedLocator is required in newer matplotlib versions before setting labels
			ax.set_xticks(ax.get_xticks()) 
			ax.set_xticklabels(
				ax.get_xticklabels(), 
				rotation=rotate, 
				ha='right', 
				rotation_mode="anchor"
			)

		# Clean up borders (top and right spines)
		sns.despine()

		plt.tight_layout()

		if file:
			plt.savefig(file, dpi=300, bbox_inches="tight")
			print(f"Violin plot saved to {file}")
			plt.close()
		else:
			plt.show()


def js_div_dot(
	data: pl.DataFrame,
	x_col: str = "sample_type", 
	y_col: str = "js_divergence", 
	hue_col: Optional[str] = "sample_type",
	x_label: str = "Sample Type",
	y_label: str = "Jensen-Shannon Divergence",
	title: str = "JS Divergence vs Ground Truth",
	rotate: Optional[int] = None, 
	file: Optional[str] = None,
	# Visual Customization Arguments
	figsize: Tuple[float, float] = (5, 5),
	palette: str = "deep",
	point_size: float = 8,
	point_alpha: float = 0.7,
	point_jitter: float = 0.2,
	linewidth: float = 0,
	edgecolor: str = "black"
) -> None:
	"""
	Generates a strip (dot) plot for JS Divergence.
	Accepts Polars or Pandas DataFrames.

	Parameters:
	-----------
	data : pl.DataFrame or pd.DataFrame
		Input DataFrame containing the data to plot.
	x_col : str, default "sample_type"
		Column name for the x-axis.
	y_col : str, default "js_divergence"
		Column name for the y-axis.
	hue_col : str, optional, default "sample_type"
		Column name for color grouping.
	x_label : str, default "Sample Type"
		Label for the x-axis.
	y_label : str, default "Jensen-Shannon Divergence"
		Label for the y-axis.
	title : str, default "JS Divergence vs Ground Truth"
		Main title of the plot.
	rotate : int, optional
		Degrees to rotate x-axis tick labels.
	file : str, optional
		Path to save the figure. If None, displays the plot.
	figsize : Tuple[float, float], default (5, 5)
		Width and height of the figure in inches.
	palette : str, default "deep"
		Seaborn color palette name.
	point_size : float, default 8
		Radius of the points.
	point_alpha : float, default 0.7
		Transparency level of the points (0 to 1).
	point_jitter : float, default 0.2
		Amount of horizontal jitter to separate overlapping points.
	linewidth : float, default 0
		Width of the border around the points. Set to 1 for a defined border.
	edgecolor : str, default "grey"
		Color of the border around the points (if linewidth > 0).
	"""

	# Set context only for this plot
	with sns.plotting_context("paper", font_scale=1.5), sns.axes_style("ticks"):
		
		# Initialize figure inside the context
		fig, ax = plt.subplots(figsize=figsize)
		
		# Strip Plot
		sns.stripplot(
			data=data, 
			x=x_col, 
			y=y_col,
			hue=hue_col,
			size=point_size,
			jitter=point_jitter, 
			alpha=point_alpha, 
			linewidth=linewidth,
			edgecolor=edgecolor,
			palette=palette,
			legend=False, # Usually False for strip plots where x=hue
			ax=ax
		)
		
		# Set labels using the Axes object
		ax.set_xlabel(x_label)
		ax.set_ylabel(y_label)
		ax.set_title(title, pad=20)
		
		# Handle Rotation
		if rotate is not None:
			ax.set_xticks(ax.get_xticks())
			ax.set_xticklabels(
				ax.get_xticklabels(), 
				rotation=rotate, 
				ha='right', 
				rotation_mode="anchor"
			)

		# Clean up borders
		sns.despine()

		plt.tight_layout()

		if file:
			plt.savefig(file, dpi=300, bbox_inches="tight")
			print(f"Dot Plot saved to {file}")
			plt.close()
		else:
			plt.show()



# %% [markdown]
# ### Analysis Functions

# %%

def get_ground_truth(orig: pl.DataFrame, truth_set: pl.DataFrame, only_ct: bool = True) -> pl.DataFrame:
	if only_ct:
		ct_snv = orig.pipe(ct_filter)
		nct_snv = orig.pipe(lambda df : ct_filter(df, invert=True))
		true_ct_snv = ct_snv.join(truth_set, on = ["chrom", "pos", "ref", "alt"], how ="semi")
		ground_truth = pl.concat([true_ct_snv, nct_snv]) #.pipe(natural_sort_variants)
	else:
		ground_truth = orig.join(truth_set, on = ["chrom", "pos", "ref", "alt"], how ="semi")
	return ground_truth

def trinuc_context_count(snvs: pl.DataFrame, ref_fasta_path: str) -> np.ndarray: 
	return build_mutation_count_matrix(annotate_variant_context(snvs, ref_fasta_path))["count"].to_numpy()

def filter_mobsnvf(mobsnvf_res: pl.DataFrame, fp_cut: float = 1e-09) -> pl.DataFrame:
	return fdr_cut_pred(mobsnvf_res, score_col="FOBP", fp_cut=fp_cut).filter(pl.col("pred"))

def ffpesig_correct(trinuc_context_count: np.ndarray) -> np.ndarray:
	corrected_profile, corrected_solutions = correct_FFPE_profile(
		V = trinuc_context_count,
		W1 = ffpe_sig_unrepaired
	)
	return corrected_profile

## Setup
ref_fasta_path = repo_root / "data/ref/Homo_sapiens_assembly38.fasta"
ffpe_snvf_root = repo_root / "ffpe-snvf"
ground_truth_root = repo_root / "ground-truth"
master_ground_truth_variant_set = {
	"EGAD00001004066": "somatic_filtered-exome",
	"EGAD50000001950": "filtered_pass-orientation-exome",
}
fp_cut = 1e-10

## Convert Wide to long
sample_type_map = {
	'ffpe.js_divergence': "Unfiltered", 
	'mobsnvf.js_divergence': "MOBSNVF", 
	'vafsnvf.js_divergence': "VAFSNVF",
	'ffpesig.js_divergence': "FFPESig",
	"ffpolish.js_divergence" : "FFPolish",
	"ideafix.js_divergence" : "Ideafix",
	"sobdetector.js_divergence" : "SOBDetector",
	"gatk-obmm.js_divergence" : "GATK-OBMM",
	"ffperase.js_divergence" : "FFPErase",
}


# %%
# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #
def load_or_compute_ffpesig(orig_tncc: np.ndarray, outdir: Path, sample: str, ct_only: bool = True) -> np.ndarray:
    """FFPESig correction derived from the FFPE spectrum, cached to disk.

    If ct_only=True, only the C>T block (SBS96 indices 32:48) is replaced
    with FFPESig-corrected counts; all other classes retain raw FFPE counts.
    """
    cache = outdir / f"{sample}_ffpesig_tncc_ct_{ct_only}.npy"
    if cache.exists():
        return np.load(cache)

    corrected = ffpesig_correct(orig_tncc)

    if ct_only:
        tncc = orig_tncc.copy()
        tncc[32:48] = corrected[32:48]
    else:
        tncc = corrected

    np.save(cache, tncc)
    return tncc

def make_non_ct_match_ffpe(ffpe: pl.DataFrame, filtered_variants: pl.DataFrame) -> pl.DataFrame:
	## Get the non c>t from ffpe
	ffpe_non_ct = ct_filter(ffpe, invert = True)
	## Get the c>t from filtered variants
	filtered_ct = ct_filter(filtered_variants)
	non_ct_matched = pl.concat([ffpe_non_ct, filtered_ct])
	return non_ct_matched

def select_variant_cols(df: pl.DataFrame) -> pl.DataFrame:
	return df.select("chrom", "pos", "ref", "alt")

# --------------------------------------------------------------------------- #
# Model registry
# --------------------------------------------------------------------------- #
@dataclass
class Model:
	name: str                                              # dir + filename token, e.g. "mobsnvf"
	label: str                                             # plot label, e.g. "MOBSNVF"
	filter_fn: Callable[[pl.DataFrame], pl.DataFrame]      # downstream filtering rule
	ext: str = "snv"                                       # file extension after the model token

	def load(self, root: str, dataset: str, variant_set: str, sample: str) -> pl.DataFrame:
		path = Path(root) / dataset / variant_set / self.name / sample / f"{sample}.{self.name}.{self.ext}"
		return pl.read_csv(path, separator="\t", infer_schema_length=10000).pipe(self.filter_fn).pipe(select_variant_cols).pipe(snv_filter)


# NOTE: fp_cut is referenced as a module-level global, mirroring your original code.
MODELS = [
	Model("mobsnvf", "MOBSNVF", lambda df: df.filter(((pl.col("FOBP") <= 1e-10)) | (pl.col("FOBP").is_null()))),
	Model("vafsnvf", "VAFSNVF", lambda df: df.with_columns(pl.col("VAFF").cast(pl.Float64)).filter(((pl.col("VAFF") >= 0.05)) | (pl.col("VAFF").is_null()))),
	Model("ffperase", "FFPErase", lambda df: df.filter(~pl.col("ARTIFACT_predicts")).rename(lambda col : col.lower().replace("chr", "chrom").replace("start", "pos")), "tsv"),
	Model("ffpolish", "FFPolish", lambda df: df.filter(pl.col("ffpolish_pred") == 1), "tsv"),
	Model("ideafix", "Ideafix", lambda df: df.filter(pl.col("deamination").is_in(["deamination", "non-PASS"])), "tsv"),
	Model("sobdetector", "SOBDetector", lambda df: df.filter(pl.col("artiStatus") == "snv")),
	Model("gatk-obmm", "GATK-OBMM", lambda df: df.filter(pl.col("filter") == "PASS"), "tsv"),
]

# Labels for the non-model spectra
BASE_LABELS = {"ffpe": "FFPE", "truth": "In FF", "ffpesig": "FFPESig"}
LABELS = {**BASE_LABELS, **{m.name: m.label for m in MODELS}}

# Filename tokens for individual plots (models default to "<name>-filtered")
FILE_TOKENS = {"ffpe": "ffpe", "truth": "ground-truth", "ffpesig": "ffpesig-corrected"}


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def process_dataset(dataset: str, variant_set: str) -> None:
	print(f"Processing Dataset: {dataset} | Variant Set: {variant_set}")
	sample_paths = sorted(
		(Path(ffpe_snvf_root) / dataset / variant_set / "gatk-obmm").glob("*/*.gatk-obmm.tsv")
	)

	js_divergence = []

	for path in tqdm(sample_paths):
		sample_name = path.parent.name

		# Base FFPE call set
		ffpe = pl.read_csv(path, separator="\t").pipe(snv_filter).pipe(select_variant_cols)

		# Ground truth
		gt_variant_set = master_ground_truth_variant_set[dataset]
		truth_base = Path(ground_truth_root) / dataset / gt_variant_set / sample_name
		truth_parquet = truth_base / f"{sample_name}.ground-truth.parquet"
		truth_tsv = truth_base / f"{sample_name}.ground-truth.tsv"
		truth_set = (
			pl.read_parquet(truth_parquet)
			if truth_parquet.exists()
			else pl.read_csv(truth_tsv, separator="\t")
		).filter(pl.col("truth"))
		ground_truth = get_ground_truth(ffpe, truth_set, only_ct=True)

		# ## Fresh Frozen
		# pooled_ff_path = Path(dataset) / "pooled_ff" / variant_set.replace("-micr1234", "") /  f"{sample_name}.pooled-ff.tsv"
		# pooled_ff = pl.read_csv(pooled_ff_path, separator="\t")

		# Output dir
		spectrum_outdir = (
			Path(dataset) / variant_set / "plots" / "mutation-spectrum_gt_ct" / sample_name
		)
		spectrum_outdir.mkdir(parents=True, exist_ok=True)

		# ---- Trinucleotide context counts for every spectrum ---------------- #
		tncc = {
			"ffpe":  trinuc_context_count(ffpe, ref_fasta_path),
			"truth": trinuc_context_count(ground_truth, ref_fasta_path),
		}
		for m in MODELS:
			variants = m.load(ffpe_snvf_root, dataset, variant_set, sample_name)
			# if m.name in ["mobsnvf", "vafsnvf", "ffpolish", "ideafix"]:
			variants = make_non_ct_match_ffpe(ffpe, variants)
			tncc[m.name] = trinuc_context_count(variants, ref_fasta_path)

		tncc["ffpesig"] = load_or_compute_ffpesig(tncc["ffpe"], spectrum_outdir, sample_name)

		y_lim = tncc["ffpe"].max()

		# ---- Individual plots ---------------------------------------------- #
		for key, spectrum in tncc.items():
			token = FILE_TOKENS.get(key, f"{key}-filtered")
			plot_sbs96_signature(
				spectrum, base_fontsize=6, ylim=y_lim, label=LABELS[key],
				file=spectrum_outdir / f"{sample_name}_{token}.pdf",
			)

		# ---- Combined stacked panel ---------------------------------------- #
		panel_order = ["ffpe", "truth", "ffpesig", *[m.name for m in MODELS]]
		fig, axes = plt.subplots(len(panel_order), 1, figsize=(12, 2 * len(panel_order)))
		for ax, key in zip(np.atleast_1d(axes), panel_order):
			plot_sbs96_signature(tncc[key], base_fontsize=6, ylim=y_lim, label=LABELS[key], ax=ax)
		plt.tight_layout()
		plt.savefig(spectrum_outdir / f"{sample_name}_combined_panel.pdf",
					bbox_inches="tight", dpi=300)
		plt.close(fig)

		# ---- Jensen-Shannon divergence (base=2 keeps range [0, 1]) --------- #
		per_sample = {"dataset": f"ENA_{dataset}", "sample_name": sample_name}
		for key in (k for k in tncc if k != "truth"):
			per_sample[f"{key}.js_divergence"] = (
				jensenshannon(tncc[key], tncc["truth"], base=2) ** 2
			)
		js_divergence.append(per_sample)

	# ----------------------------------------------------------------------- #
	# Aggregate + plot
	# ----------------------------------------------------------------------- #
	js_outdir = Path(dataset) / variant_set / "plots" / "js-divergence_gt_ct"
	js_outdir.mkdir(parents=True, exist_ok=True)

	js_divergence_df = pl.DataFrame(js_divergence)
	js_divergence_df.write_csv(
		js_outdir / f"jensen-shannon-divergence.tsv", separator="\t"
	)

	js_cols = [c for c in js_divergence_df.columns if c.endswith(".js_divergence")]
	js_divergence_long = (
		js_divergence_df.unpivot(
			index=["dataset", "sample_name"],
			on=js_cols,
			variable_name="sample_type",
			value_name="js_divergence",
		)
		.with_columns(
			pl.col("sample_type").map_elements(lambda x: sample_type_map.get(x, x), return_dtype=str)
		)
	)

	title = dataset_names.get(dataset, dataset)
	js_div_violin(
		js_divergence_long,
		file=js_outdir / "jansen-shannon-divergence_violin-plot.pdf",
		title=title,
		rotate=30,
	)
	js_div_dot(
		js_divergence_long,
		file=js_outdir / "jansen-shannon-divergence_dot-plot.pdf",
		title=title,
		rotate=30,
	)


# %% [markdown]
# ## Process Datasets

# %%
process_dataset(
	dataset = "EGAD00001004066",
	variant_set = "somatic_filtered-exome-blacklist-micr1234"
)


