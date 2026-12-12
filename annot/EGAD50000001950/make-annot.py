# %%
import polars as pl
import os

os.environ["POLARS_MAX_THREADS"] = "1"

# %%
sample = pl.read_csv("samples.csv")
sample_file = pl.read_csv("sample_file.csv")

# %%
json_dtypes = pl.List(
    pl.Struct({
        "case_control": pl.String,
        "organism_part": pl.String,
    })
)

sample = (
    sample
    .with_columns(
        pl.col("extra_attributes").str.json_decode(json_dtypes).list.first()
    )
    .unnest("extra_attributes")
    .rename({"accession_id": "sample_accession_id", "alias":"sample_alias", "subject_id":"case_id"})
)

# %%
sample_file = (
    sample_file
    .with_columns(
        pl.col("file_name").str.extract(r"^(.*)_[12][._]").alias("sample_name")
    )
    .group_by("sample_accession_id", "sample_alias", "sample_name", maintain_order=True)
    .agg(
        pl.col("file_name", "file_accession_id").str.join(",")
    )
    .rename({"file_name": "fq_name", "file_accession_id": "fq_accession_id",})
)

# %%
sample_file

# %%
sample

# %%
sample_annot = sample_file.join(sample, on = ["sample_accession_id", "sample_alias"])
sample_annot = sample_annot.with_columns(
    pl.when(pl.col("sample_alias").str.contains("FormalinFixed", literal=True))
    .then(pl.lit("FFPE"))
    .otherwise(pl.lit("Fresh Frozen"))
    .alias("preservation"),

    pl.when(pl.col("sample_alias").str.ends_with("_C"))
    .then(pl.lit("Normal"))
    .otherwise(pl.lit("Tumor"))
    .alias("sample_type"),
)


# %%
sample_annot = sample_annot.select(
    [
		'sample_name',
		'sample_alias', 
		"case_id",
		'preservation', 
		'sample_type',
		'title', 
		'description',
		'biological_sex', 
		'phenotype', 
		'case_control', 
		'organism_part',
		'fq_name',
		'sample_accession_id',  
		'fq_accession_id', 
		'submission_accession_id',
		'created_at', 
		'edited_at',
	]
)

# %%
sample_annot.write_csv("sample_annotations.tsv", separator="\t")


