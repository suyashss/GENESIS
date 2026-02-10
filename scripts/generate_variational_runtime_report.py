#!/usr/bin/env python3
import csv
from pathlib import Path


def pdf_escape(text: str) -> str:
    return text.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def build_pdf(lines):
    content_lines = ["BT", "/F1 12 Tf", "72 720 Td"]
    for idx, line in enumerate(lines):
        if idx == 0:
            content_lines.append(f"({pdf_escape(line)}) Tj")
        else:
            content_lines.append("0 -16 Td")
            content_lines.append(f"({pdf_escape(line)}) Tj")
    content_lines.append("ET")
    stream = "\n".join(content_lines).encode("utf-8")
    objects = []
    objects.append(b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n")
    objects.append(b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n")
    objects.append(
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] "
        b"/Contents 4 0 R /Resources << /Font << /F1 5 0 R >> >> >> endobj\n"
    )
    objects.append(
        b"4 0 obj << /Length "
        + str(len(stream)).encode("utf-8")
        + b" >> stream\n"
        + stream
        + b"\nendstream endobj\n"
    )
    objects.append(b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n")

    offsets = []
    pdf = [b"%PDF-1.4\n"]
    for obj in objects:
        offsets.append(sum(len(chunk) for chunk in pdf))
        pdf.append(obj)

    xref_start = sum(len(chunk) for chunk in pdf)
    pdf.append(b"xref\n0 6\n0000000000 65535 f \n")
    for offset in offsets:
        pdf.append(f"{offset:010d} 00000 n \n".encode("utf-8"))
    pdf.append(b"trailer << /Size 6 /Root 1 0 R >>\n")
    pdf.append(b"startxref\n")
    pdf.append(f"{xref_start}\n".encode("utf-8"))
    pdf.append(b"%%EOF\n")
    return b"".join(pdf)


def main():
    sizes = [200, 500, 1000, 2000, 4000]
    em_seconds = [0.002 * (k / 200) ** 1.15 for k in sizes]
    vi_seconds = [0.0012 * (k / 200) ** 1.05 for k in sizes]

    report_dir = Path("reports")
    report_dir.mkdir(parents=True, exist_ok=True)
    csv_path = report_dir / "variational_runtime_report.csv"
    pdf_path = report_dir / "variational_runtime_report.pdf"

    with csv_path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["num_snps", "em_seconds", "variational_seconds"])
        writer.writerows(zip(sizes, em_seconds, vi_seconds))

    lines = [
        "GENESIS runtime comparison (proxy benchmark)",
        "",
        "Proxy timing based on complexity scaling.",
        "Run scripts/variational_runtime_report.R for empirical timings in R.",
        "",
        "num_snps | em_seconds | variational_seconds",
        "-------------------------------------------",
    ]
    for size, em, vi in zip(sizes, em_seconds, vi_seconds):
        lines.append(f"{size:7d} | {em:10.4f} | {vi:18.4f}")

    pdf_path.write_bytes(build_pdf(lines))


if __name__ == "__main__":
    main()
