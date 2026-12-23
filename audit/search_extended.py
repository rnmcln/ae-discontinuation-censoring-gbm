"""Extended PubMed search (titles, abstracts and publication types; randomised trials not excluded).
Prints the number of records and writes extended_pmids.txt. Screening decisions are in search_extended_records.csv."""
import json, os, urllib.parse, urllib.request
TERM = ('(glioblastoma[tiab] OR glioblastomas[tiab] OR GBM[tiab] OR "high-grade glioma"[tiab] OR "high-grade '
        'gliomas"[tiab] OR "high grade glioma"[tiab] OR "high grade gliomas"[tiab] OR "malignant glioma"[tiab'
        '] OR "malignant gliomas"[tiab] OR "anaplastic glioma"[tiab] OR "anaplastic gliomas"[tiab] OR "recurr'
        'ent glioma"[tiab] OR "recurrent gliomas"[tiab] OR "glioblastoma"[mh]) AND ("Clinical Trial, Phase II'
        '"[pt] OR "phase II"[tiab] OR "phase 2"[tiab] OR "phase IIa"[tiab] OR "phase 2a"[tiab] OR "phase IIb"'
        '[tiab] OR "phase 2b"[tiab] OR "phase I/II"[tiab] OR "phase 1/2"[tiab] OR "phase Ib/II"[tiab] OR "pha'
        'se 1b/2"[tiab] OR "phase 0/II"[tiab]) AND survival[tiab] AND 2015:2025[dp] NOT (review[pt] OR "syste'
        'matic review"[pt] OR "meta-analysis"[pt] OR comment[pt] OR editorial[pt])')
kw = dict(db="pubmed", term=TERM, retmax=3000, retmode="json")
if os.environ.get("NCBI_API_KEY"):
    kw["api_key"] = os.environ["NCBI_API_KEY"]
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode(kw)
ids = json.loads(urllib.request.urlopen(url, timeout=60).read())["esearchresult"]["idlist"]
open("extended_pmids.txt", "w").write("\n".join(ids))
print(len(ids))
