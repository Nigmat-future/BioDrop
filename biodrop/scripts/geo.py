"""Read public human GEO RNA-seq records. Only GSE52778 has a curated design."""

import csv
import gzip
import io
import re
import tarfile
import warnings
from collections import defaultdict
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np
import pandas as pd
import requests

from analysis import check, digest, dump

MIB = 1024 * 1024
GEO = "https://www.ncbi.nlm.nih.gov/geo"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo"
DOI = "10.1371/journal.pone.0099625"
PAPER = f"https://journals.plos.org/plosone/article/file?id={DOI}&type=manuscript"
PLOS_XML = (
    "https://corpus-prod.f505aadad1e46610c8f8563037eb3c4b.r2.cloudflarestorage.com/"
    f"{DOI}/1/pone.0099625.xml"
)
AIRWAY = "https://bioconductor.org/packages/3.24/data/experiment/src/contrib/airway_1.34.0.tar.gz"
ENA = (
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP033351&result=read_run"
    "&fields=run_accession,sample_accession,experiment_accession,sample_title,fastq_ftp,instrument_model&format=tsv"
)
DIFF = "GSE52778_Dex_vs_Untreated_gene_exp.diff.gz"
# Verify the reviewed artifacts before parsing any serialized data.
PINS = {
    "airway.tar.gz": "e317068add8ee4e27089712e4c131dbee21452622781700fb08ce2a946e189bd",
    "original.diff.gz": "6c6ca5ce509e98ea9d5fb9aef698b2a0fbf4c778997c7ceaf95a42cbf15eb63f",
    "paper.xml": "856297c7f0c5f0cb1619d4f979805a85e986ad4020214d616d4643cc12aec768",
}
FEATURES = ["CRISPLD2", "FKBP5", "DUSP1", "KLF15", "PER1", "TSC22D3", "GAPDH", "RPL19"]
QUESTION = "地塞米松处理后，气道平滑肌细胞的 CRISPLD2 表达有何变化？"


def _download(url, limit):
    # Only fixed endpoints and validated accessions/filenames enter this function.
    target = urlsplit(url)
    check(
        target.scheme == "https"
        and target.netloc
        in {
            "www.ncbi.nlm.nih.gov",
            "ftp.ncbi.nlm.nih.gov",
            "www.ebi.ac.uk",
            "bioconductor.org",
            "journals.plos.org",
            urlsplit(PLOS_XML).netloc,
        },
        "Untrusted GEO source",
    )
    with requests.get(url, stream=True, timeout=(10, 60), allow_redirects=False) as r:
        if r.is_redirect and url == PAPER:
            location = r.headers["Location"]
            check(location.partition("?")[0] == PLOS_XML, "Unexpected PLOS redirect")
            yield from _download(location, limit)
            return
        check(
            r.status_code == 200,
            f"HTTP {r.status_code} from {target.netloc}{target.path}",
        )
        check(int(r.headers.get("Content-Length", 0)) <= limit, "GEO file too large")
        yield from r.iter_content(64 * 1024)


def _save(path, url, cache, limit):
    def blocks():
        if cache is None:
            yield from _download(url, limit)
        else:
            src = cache / path.name
            check(
                src.is_file()
                and src.resolve().parent == cache.resolve()
                and not src.is_symlink(),
                f"Missing or unsafe cache file: {path.name}",
            )
            with src.open("rb") as stream:
                while block := stream.read(64 * 1024):
                    yield block

    partial = path.with_name(path.name + ".part")
    f = partial.open("xb")
    try:
        with f:
            for block in blocks():
                check(
                    f.tell() + len(block) <= limit, f"GEO file too large: {path.name}"
                )
                f.write(block)
            check(f.tell(), f"Empty GEO file: {path.name}")
        sha = digest(partial)
        if path.name in PINS:
            check(sha == PINS[path.name], f"Unexpected SHA256 for {path.name}")
        partial.rename(path)
    except requests.RequestException as exc:
        # Signed redirects must not leak into diagnostics or manifests.
        raise OSError(f"Failed to fetch {path.name} ({type(exc).__name__})") from None
    finally:
        partial.unlink(missing_ok=True)
    return {"url": url, "sha256": sha, "path": f"sources/{path.name}"}


def _series(path, acc, question):
    fields = defaultdict(list)
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        key, sep, value = line.partition(" = ")
        if sep:
            fields[key.removeprefix("!Series_")].append(value.strip())
    check(
        fields["^SERIES"] == fields["geo_accession"] == [acc], "GEO accession mismatch"
    )
    check(
        len(fields["status"]) == 1 and fields["status"][0].startswith("Public on "),
        "Expected a public GEO series",
    )
    check(
        set(fields["sample_organism"]) == {"Homo sapiens"}
        and set(fields["sample_taxid"]) <= {"9606"}
        and set(fields["type"])
        == {"Expression profiling by high throughput sequencing"},
        "Only human RNA-seq series are supported",
    )
    samples = fields["sample_id"]
    check(
        samples
        and len(samples) == len(set(samples))
        and all(re.fullmatch(r"GSM[0-9]+", s) for s in samples),
        "Invalid GEO sample IDs",
    )
    info = {
        key: " ".join(fields[key]) for key in ("title", "summary", "overall_design")
    }
    check(
        info["title"] and (info["summary"] or info["overall_design"]),
        "Incomplete GEO metadata",
    )
    # Conservative screen only. The study scope and design still require review.
    description = re.sub(
        r"\bnon[- ]?infectious\b|非感染性",
        "",
        " ".join([*info.values(), question or ""]),
        flags=re.I,
    )
    check(
        not re.search(
            r"\b(?:infect\w*|\w*virus\w*|viral|pathogens?|bacteri(?:a|al)|covid\w*|sars\w*|hiv\w*|"
            r"influenza|tuberculosis|sepsis|malaria|hepatitis [abc])\b|感染|病毒|病原|细菌|新冠",
            description,
            re.I,
        ),
        "Only non-infectious human studies are supported",
    )
    return dict(
        info,
        accession=acc,
        question=question,
        public_status=fields["status"][0],
        organism="Homo sapiens",
        type=fields["type"],
        platforms=fields["platform_id"],
        sample_ids=samples,
        pubmed=fields["pubmed_id"],
        relations=fields["relation"],
        supplementary_files=fields["supplementary_file"],
    )


def _raw_table(path, samples):
    """Check the NCBI matrix without changing its compressed bytes or assigning groups."""
    with gzip.open(path, "rb") as f:
        budget = 256 * MIB

        def line():
            nonlocal budget
            data = f.readline(2 * MIB)
            budget -= len(data)
            check(budget >= 0 and len(data) < 2 * MIB, "Expanded raw counts too large")
            return data.rstrip(b"\r\n").split(b"\t") if data else None

        header = line()
        check(header and header[0] == b"GeneID", "Expected GEO GeneID counts")
        ids = [x.decode("ascii") for x in header[1:]]
        check(
            ids and len(set(ids)) == len(ids) and set(ids) <= set(samples),
            "Raw count columns do not match GEO samples",
        )
        genes = set()
        while row := line():
            check(
                len(row) == len(header) and all(x.isdigit() for x in row),
                "Expected nonnegative integer GEO counts",
            )
            check(
                len(row[0]) <= 16 and row[0] not in genes and len(genes) < 200_000,
                "Invalid or duplicate GeneID",
            )
            genes.add(row[0])
        check(genes, "Empty GEO count matrix")
        return {"genes": len(genes), "sample_ids": ids}


def _matches_airway(question):
    # Avoid silently treating a different arm, time point or contrast as the paper's.
    if not re.search(r"(?<![a-z])dex(?:amethasone)?(?![a-z])|地塞米松", question, re.I):
        return False
    # A comparison with the paper itself is compatible with the fixed contrast.
    contrast = re.sub(
        r"(?:与|和)?(?:原文|文献|论文)(?:结果|结论)?(?:相比|对比)|对比(?:原文|文献|论文)",
        "",
        question,
    )
    if re.search(
        r"(?<![a-z])(?:vs|versus)(?![a-z])|相比|对比", contrast, re.I
    ) and not re.search(
        r"(?<![a-z])(?:controls?|untreated|vehicle)(?![a-z])|对照|未处理",
        question,
        re.I,
    ):
        return False
    return not re.search(
        r"albuterol|salbutamol|\balb\b|沙丁胺醇|舒喘灵|联合|co-treatment|"
        r"combination|time.course|时间序列|剂量反应|dose.response|"
        r"\b(?:mouse|mice|rats?)\b|小鼠|大鼠|"
        r"(?<!\d)(?!18(?:\D|$))\d+\s*(?:小时|h(?![a-z])|hours?)",
        question,
        re.I,
    )


def fetch(
    accession: str,
    dest: Path,
    question: str | None = None,
    *,
    cache: Path | None = None,
    raw: bool = False,
) -> Path:
    """Return input/request.json for a curated contrast, otherwise inventory.json.

    A supplied sources directory is read-only and strictly offline. Never send the
    research question to a service or derive a download URL from free-form text.
    """
    acc = accession.strip().upper()
    check(re.fullmatch(r"GSE[1-9][0-9]{0,8}", acc), "Expected a GEO GSE accession")
    if question is not None:
        question = question.strip()
        check(question, "Empty research question")
    dest.mkdir(parents=True, exist_ok=True)
    check(not dest.is_symlink() and not any(dest.iterdir()), "Use a new GEO directory")
    sources = dest / "sources"
    sources.mkdir()
    records = {}

    def get(name, url, mb=2):
        path = sources / name
        records[name] = _save(path, url, cache, mb * MIB)
        return path

    series = get(
        "geo.txt", f"{GEO}/query/acc.cgi?acc={acc}&targ=self&form=text&view=full"
    )
    info = _series(series, acc, question)
    group = acc[:-3] + "nnn" if len(acc) > 6 else "GSEnnn"
    base = f"{FTP}/rnaseq_counts/{group}/"
    # The reviewed five-file airway cache predates inventory support.
    if acc == "GSE52778":
        names = ["GSE52778_raw_counts_GRCh38.p13_NCBI.tsv.gz"]
    else:
        catalog = get("downloads.txt", f"{GEO}/download/?type=rnaseq_counts&acc={acc}")
        names = sorted(
            set(
                re.findall(
                    rf'href="{re.escape(base)}({acc}_raw_counts_GRCh38\.p[0-9]{{1,3}}_NCBI\.tsv\.gz)"',
                    catalog.read_text(encoding="utf-8"),
                )
            )
        )
    info["raw_counts"] = [base + name for name in names]
    info["sources"] = records
    info["status"] = "needs_review"
    info["reason"] = (
        "Review scope, raw counts, sample identities, groups, donors, "
        "pairing and batches before creating a request."
    )
    if raw:
        if len(names) == 1:
            matrix = get(names[0], base + names[0], 64)
            info["matrix"] = _raw_table(matrix, info["sample_ids"])
        else:
            info["reason"] = "No unique NCBI human raw count matrix. " + info["reason"]

    result = dest / "inventory.json"
    if acc == "GSE52778":
        if question and not _matches_airway(question):
            info["reason"] = (
                "GSE52778 supports only 18 h Dex vs Control in airway smooth "
                "muscle. Confirm the question and contrast before proceeding."
            )
        else:
            check(
                "24926665" in info["pubmed"]
                and any("SRP033351" in x for x in info["relations"]),
                "Unexpected airway publication or study",
            )
            diff = f"{FTP}/series/{group}/{acc}/suppl/{DIFF}"
            check(
                any(
                    x.replace("ftp://", "https://") == diff
                    for x in info["supplementary_files"]
                ),
                "Missing published Dex vs Untreated result",
            )
            get("original.diff.gz", diff)
            get("paper.xml", PAPER)
            get("ena.tsv", ENA)
            get("airway.tar.gz", AIRWAY, 32)
            result = _airway(dest, info["sample_ids"], question or QUESTION)
            info.update(
                status="prepared",
                question=question or QUESTION,
                request="input/request.json",
            )
            del info["reason"]
    dump(dest / "inventory.json", info)
    return result


def _samples(sources, sample_ids, matrix, sra):
    fields = {}
    for row in csv.reader(io.StringIO(matrix.decode()), delimiter="\t"):
        if row and row[0] in ("!Sample_title", "!Sample_geo_accession"):
            fields[row[0]] = row[1:]
        elif row and row[0] == "!Sample_characteristics_ch1":
            fields[row[1].split(": ")[0]] = [s.split(": ", 1)[1] for s in row[1:]]
    geo = pd.DataFrame(fields)
    check(
        len(geo) == len(sample_ids) == 16
        and set(geo["!Sample_geo_accession"]) == set(sample_ids),
        "GEO and airway sample IDs differ",
    )
    geo.to_csv(sources / "geo16.tsv", sep="\t", index=False)

    # Verify the complete public run crosswalk before selecting the published subset.
    ena = pd.read_csv(sources / "ena.tsv", sep="\t", dtype=str, keep_default_na=False)
    crosswalk = (
        pd.read_csv(io.BytesIO(sra), dtype=str)
        .merge(
            geo,
            left_on="SampleName",
            right_on="!Sample_geo_accession",
            validate="one_to_one",
        )
        .merge(ena, left_on="Run", right_on="run_accession", validate="one_to_one")
    )
    check(
        len(crosswalk) == len(ena) == 16
        and (crosswalk.Experiment == crosswalk.experiment_accession).all()
        and (crosswalk.BioSample == crosswalk.sample_accession).all()
        and (crosswalk["!Sample_title"] == crosswalk.sample_title).all(),
        "ENA sample identity mismatch",
    )
    table = pd.read_csv(sources / "sample_table.csv", index_col=0, dtype=str)
    runs = table.merge(
        crosswalk,
        on=["Run", "SampleName", "Experiment", "BioSample"],
        validate="one_to_one",
    )
    pairs = pd.crosstab(runs.cell, runs.dex)
    check(
        len(runs) == 8
        and list(runs.Run) == list(table.index)
        and (runs.albut == "untrt").all()
        and (runs.cell == runs["cell line"]).all()
        and (
            runs.dex.map({"trt": "Dexamethasone", "untrt": "Untreated"})
            == runs.treatment
        ).all()
        and set(runs.ercc_mix) == {"-", "1"}
        and pairs.shape == (4, 2)
        and (pairs == 1).all().all(),
        "Expected four paired Dex and Untreated donors",
    )
    meta = pd.DataFrame(
        dict(
            id=runs.Run,
            donor=runs.cell,
            group=runs.dex.map({"trt": "Dex", "untrt": "Control"}),
            batch=runs.ercc_mix.map({"-": "ERCC_dash", "1": "ERCC_1"}),
            GSM=runs.SampleName,
            ercc_mix=runs.ercc_mix,
        )
    )
    return table, meta


def _airway(dest, sample_ids, question):
    import rdata

    sources = dest / "sources"
    with tarfile.open(sources / "airway.tar.gz", "r:gz") as archive:
        # The package SHA256 was pinned above. Read fixed data members only.
        def member(name):
            info = archive.getmember("airway/" + name)
            check(
                info.isfile() and info.size <= 8 * MIB,
                "Unexpected airway archive member",
            )
            return archive.extractfile(info).read()

        (sources / "sample_table.csv").write_bytes(
            member("inst/extdata/sample_table.csv")
        )
        table, meta = _samples(
            sources,
            sample_ids,
            member("inst/extdata/GSE52778_series_matrix.txt"),
            member("inst/extdata/SraRunInfo_SRP033351.csv"),
        )
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="Missing constructor.*")
            data = rdata.parser.parse_data(member("data/airway.RData"))
            study = rdata.conversion.convert(data)["airway"]

    check(
        list(study.colData.rownames) == list(meta.id)
        and pd.DataFrame(study.colData.listData)
        .astype(str)
        .equals(table.reset_index(drop=True)),
        "airway colData and sample table differ",
    )
    counts = study.assays.data.listData["counts"]
    ids = pd.Index(study.rowRanges.partitioning.NAMES)
    check(
        len(ids) == 63677
        and ids.is_unique
        and counts.shape == (len(ids), 8)
        and np.issubdtype(counts.dtype, np.integer)
        and counts.min() >= 0,
        "Unexpected airway count matrix",
    )
    ann = study.rowRanges.elementMetadata.listData
    genes = pd.DataFrame(
        {"ensembl": ids, "symbol": ann["symbol"], "annotation_id": ann["gene_id"]}
    )
    unique = genes.ensembl.eq(genes.annotation_id) & ~genes.symbol.duplicated(False)
    check(
        set(FEATURES) <= set(genes.loc[unique, "symbol"]),
        "Ambiguous airway display genes",
    )
    genes["gene"] = genes.ensembl.where(~genes.symbol.isin(FEATURES), genes.symbol)
    check(genes.gene.is_unique, "Duplicate airway gene labels")
    out = dest / "input"
    out.mkdir()
    meta.to_csv(out / "samples.tsv", sep="\t", index=False)
    genes.to_csv(out / "mapping.tsv", sep="\t", index=False)
    matrix = pd.DataFrame(counts, index=genes.gene, columns=meta.id)
    matrix.to_csv(out / "counts.tsv", sep="\t", index_label="gene")
    matrix.loc[FEATURES].to_csv(out / "panel-counts.tsv", sep="\t")
    request = out / "request.json"
    dump(
        request,
        dict(
            accession="GSE52778",
            question=question,
            counts="counts.tsv",
            metadata="samples.tsv",
            raw_counts_confirmed=True,
            modality="bulk",
            groups=["Control", "Dex"],
            design="paired",
            context="tissue",
            level="advanced",
            features=FEATURES,
            batch_label="ERCC 标记",
            sensitivity=True,
            publication=dict(
                kind="cuffdiff",
                table="../sources/original.diff.gz",
                mapping="mapping.tsv",
                doi=DOI,
            ),
            provenance=(
                f"Himes et al. 2014 doi:{DOI}, GSE52778/SRP033351. Four primary human airway "
                "smooth muscle cell lines from four donors, 18 h parallel Dex and vehicle conditions. "
                "Eight libraries retained per the publication, albuterol arms excluded. Authors deemed "
                "all eight suitable after QC. Bioconductor airway 1.34.0, STAR GRCh37 / Ensembl 75 "
                "integer gene counts from summarizeOverlaps. Sample identities checked against colData, "
                "GEO, SRA and ENA. Batch denotes GEO ercc_mix ('-' vs '1'). Physical sequencing "
                "batches are unknown and '-' does not establish absence. Only N052611 switches strata, "
                "so the adjusted contrast is identified by the other three pairs. The paired-only "
                "sensitivity analysis uses all four donors. The six study and Fig 1B markers plus "
                "housekeeping controls GAPDH and RPL19 are a same-study comparison. No independent "
                "validation or causal inference."
            ),
        ),
    )
    return request
