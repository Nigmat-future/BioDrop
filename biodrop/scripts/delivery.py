"""Export a reviewed, offline result without copying the project or raw inputs."""

from hashlib import sha256
import json
from pathlib import Path
import tempfile
from zipfile import ZipFile, ZIP_DEFLATED

from analysis import check, read
from report import render
from review import STAGES, passed

FILES = {
    "summary.json",
    "effects.tsv",
    "expression.tsv",
    "normalization.tsv",
    "omit-donor.tsv",
    "paired-only.tsv",
    "paired-only.json",
    "donor-differences.tsv",
    "published.tsv",
    "comparison.json",
    "comparison.tsv",
} | {
    f"{stem}.{ext}"
    for stem in ("effects", "expression-map")
    for ext in ("pdf", "svg", "tiff", "png")
}

README = """BioDrop · 0.3.0

解压整个文件夹后打开 report.html，交互功能可离线使用。查看 Methods.txt 和 analysis/ 中的原始精度结果表。
图中效应为目标组相对参考组，区间是逐基因的 95% Wald 区间。主模型图保持静态，交互报告可按实际情况切换到敏感性模型。
有两套模型时，打开 Compare models 并排查看模型结果，按显著性或效应方向筛选，导出当前筛选的完整 TSV。
design.json 包含研究设计、输入文件 SHA-256 和主要软件版本。claims.json 与 reviews.json 记录结论、限制与逐项审核。
SHA256SUMS 校验导出内容。审核快照对应原始工作目录，不是签名。AI 审核不能替代同行评议。
导出含供者代码、表达值、研究问题和审核意见，转交前请检查脱敏情况和数据使用权限。未附输入矩阵和原始样本表。
"""


def bundle(root):
    from run import verify

    verify(root)
    passed(root, "claims")
    cfg = read(root / "design/request.json")
    plan = read(root / "design/summary.json")
    plan.update(
        {
            k: cfg[k]
            for k in (
                "question",
                "groups",
                "design",
                "modality",
                "context",
                "subset",
                "level",
                "accession",
                "batch_label",
                "synthetic",
                "include_profiles",
            )
            if k in cfg
        }
    )
    if "publication" in cfg:
        plan["publication"] = {
            k: cfg["publication"][k]
            for k in ("kind", "groups", "doi")
            if k in cfg["publication"]
        }
    if cfg.get("accession", "").startswith("GSE") and cfg["accession"][3:].isdigit():
        plan["geo"] = (
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + cfg["accession"]
        )
    reviews = []
    for stage in STAGES:
        receipt = read(root / f"{stage}.review.json")
        reviews.append(
            {
                k: receipt[k]
                for k in (
                    "stage",
                    "snapshot",
                    "verdict",
                    "reason",
                    "limits",
                    "checks",
                    "backend",
                )
                if k in receipt
            }
        )
    for name in ("report.html", "Methods.txt"):
        check((root / name).resolve() == root / name, "Redirected report path")
    report = render(root, final=True)
    dest = root / f"BioDrop-{root.name}.zip"
    sums = []
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        zpath = Path(tmp) / dest.name
        with ZipFile(zpath, "w", compression=ZIP_DEFLATED, compresslevel=6) as z:

            def add(name, data):
                z.writestr(name, data)
                sums.append(f"{sha256(data).hexdigest()}  {name}\n")

            add("README.txt", README.encode("utf-8"))
            for name, obj in (
                ("design", plan),
                ("reviews", reviews),
                ("claims", read(root / "claims/summary.json")),
            ):
                add(
                    name + ".json",
                    json.dumps(obj, ensure_ascii=False, indent=2).encode("utf-8"),
                )
            for path in (
                report,
                root / "Methods.txt",
                *(root / "analysis" / name for name in sorted(FILES)),
            ):
                if path.is_file():
                    add(path.relative_to(root).as_posix(), path.read_bytes())
            z.writestr("SHA256SUMS", "".join(sums))
        verify(root)
        passed(root, "claims")
        zpath.replace(dest)
    return dest
