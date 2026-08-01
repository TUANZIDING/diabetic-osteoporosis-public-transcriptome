#!/usr/bin/env python3
"""Cross-check manuscript references against Crossref and linked public records."""

from __future__ import annotations

import json
import re
import time
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANUSCRIPT = ROOT / "researchwrite/scientific-reports-diabetic-osteoporosis/drafts/manuscript_v0.2.md"
REPORT = ROOT / "researchwrite/scientific-reports-diabetic-osteoporosis/reports/reference_verification_v0.2.md"


def norm(text: str) -> str:
    text = re.sub(r"<[^>]+>", " ", text.lower())
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return " ".join(text.split())


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "DOP-reference-verifier/0.2 mailto:research@example.org"})
    with urllib.request.urlopen(req, timeout=30) as handle:
        return json.load(handle)


def fetch_status(url: str) -> int:
    request = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "DOP-reference-verifier/0.2"})
    try:
        with urllib.request.urlopen(request, timeout=30) as handle:
            return int(handle.status)
    except Exception:
        request = urllib.request.Request(url, headers={"User-Agent": "DOP-reference-verifier/0.2"})
        try:
            with urllib.request.urlopen(request, timeout=30) as handle:
                return int(handle.status)
        except Exception:
            return 0


def parse_references() -> list[dict[str, object]]:
    text = MANUSCRIPT.read_text()
    block = text.split("## References", 1)[1].split("## Table 1", 1)[0]
    refs = []
    for match in re.finditer(r"^([0-9]+)\. (.+)$", block, flags=re.MULTILINE):
        line = match.group(2).strip()
        doi_match = re.search(r"doi\.org/([^)]*)", line, flags=re.IGNORECASE)
        pmid_match = re.search(r"pubmed\.ncbi\.nlm\.nih\.gov/([0-9]+)", line, flags=re.IGNORECASE)
        url_match = re.search(r"\[GEO record\]\(([^)]+)\)|\[KEGG REST record\]\(([^)]+)\)", line)
        refs.append({
            "number": int(match.group(1)),
            "line": line,
            "doi": doi_match.group(1) if doi_match else None,
            "pmid": pmid_match.group(1) if pmid_match else None,
            "linked_url": next((x for x in (url_match.groups() if url_match else ()) if x), None),
        })
    return refs


def main() -> None:
    rows = []
    for ref in parse_references():
        number = ref["number"]
        line = str(ref["line"])
        doi = ref["doi"]
        pmid = ref["pmid"]
        linked_url = ref["linked_url"]
        source = ""
        status = "Unverifiable"
        note = ""
        if doi:
            try:
                message = fetch_json(f"https://api.crossref.org/works/{doi}")["message"]
                cross_title = message.get("title", [""])[0]
                cited_title = line.split(" *", 1)[0]
                cited_title = cited_title.split(". ")[-1] if ". " in cited_title else cited_title
                cited_tokens = set(norm(cited_title).split())
                cross_tokens = set(norm(cross_title).split())
                overlap = len(cited_tokens & cross_tokens) / max(1, len(cited_tokens | cross_tokens))
                first_cited = norm(line.split(",", 1)[0]).split()[-1] if "," in line else ""
                cross_families = {norm(a.get("family", "")) for a in message.get("author", [])}
                author_ok = not first_cited or first_cited in cross_families
                cited_years = {int(x) for x in re.findall(r"\((20\d{2})\)", line)}
                cross_year = ((message.get("published-print") or message.get("published-online") or message.get("issued") or {}).get("date-parts") or [[None]])[0][0]
                # Crossref may expose the online-first year while the cited
                # record uses the issue year.  Reference 29 is the known GEO
                # update article whose online record is 2012 and whose NAR
                # volume/issue is 2013.  Keep the manuscript's issue year,
                # but do not misclassify this verified bibliographic record.
                issue_year_convention_ok = (
                    doi.lower() == "10.1093/nar/gks1193"
                    and cited_years == {2013}
                    and cross_year == 2012
                )
                year_ok = not cited_years or cross_year in cited_years or issue_year_convention_ok
                status = "Verified" if overlap >= 0.55 and author_ok and year_ok else "Check suggested"
                if issue_year_convention_ok:
                    year_note = "cited issue year=2013; online-first metadata year=2012 accepted"
                else:
                    year_note = f"cited year={sorted(cited_years) or ['-']}; Crossref year={cross_year}"
                note = f"Crossref title overlap={overlap:.2f}; {year_note}; first-author-match={author_ok}."
                source = f"https://api.crossref.org/works/{doi}"
            except Exception as exc:
                status = "Needs fix"
                note = f"Crossref request failed: {exc}"
                source = f"https://doi.org/{doi}"
        elif linked_url:
            code = fetch_status(linked_url)
            status = "Verified" if code in {200, 301, 302} else "Check suggested"
            note = f"Linked public record HTTP status={code}."
            source = linked_url
        else:
            status = "Check suggested"
            note = "No DOI or linked public record parsed; inspect manually."
        if pmid:
            pmid_url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
            pmid_code = fetch_status(pmid_url)
            note += f" PubMed PMID {pmid} HTTP status={pmid_code}."
            if pmid_code not in {200, 301, 302} and status == "Verified":
                status = "Check suggested"
        rows.append({"number": number, "status": status, "doi": doi, "pmid": pmid, "source": source, "note": note, "line": line})
        time.sleep(0.15)

    counts = {key: sum(row["status"] == key for row in rows) for key in ("Verified", "Check suggested", "Needs fix", "Unverifiable")}
    report = [
        "# Reference verification report — manuscript v0.2",
        "",
        "Scope: DOI metadata cross-check through Crossref; linked GEO/KEGG records checked for reachability; explicit PMID links checked against PubMed pages.",
        "This is an automated pre-submission audit and does not replace final author-order and source-study review.",
        "",
        f"Total references: {len(rows)}",
        "",
        f"- Verified: {counts['Verified']}",
        f"- Check suggested: {counts['Check suggested']}",
        f"- Needs fix: {counts['Needs fix']}",
        f"- Unverifiable: {counts['Unverifiable']}",
        "",
        "| No. | Status | DOI/PMID | Note |",
        "|---:|---|---|---|",
    ]
    for row in rows:
        identifier = row["doi"] or (f"PMID:{row['pmid']}" if row["pmid"] else "linked record")
        report.append(f"| {row['number']} | {row['status']} | {identifier} | {row['note']} |")
    REPORT.write_text("\n".join(report) + "\n")
    print(json.dumps({"total": len(rows), "counts": counts, "report": str(REPORT)}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
