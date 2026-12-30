"""Keep individual bylines in the chronology and group them in the standings."""

import re

PROJECT = "Alexey Kravatskiy"
JOINT = "Cohn / Kravatskiy / Lindow"
TEAM = "This project"


# Revisions supporting the dated entries. Most entries cite the first
# preprint. The retrospective references use the pages of a later revision.
REVISIONS = {
    "math/0207291": "v1", "math/0309430": "v1", "math/0501493": "v1",
    "math/0608426": "v1", "1008.2862": "v1",
    "1410.2536": "v2", "1507.03631": "v1", "1608.07270": "v1",
    "1609.05167": "v1", "1803.02702": "v2", "2202.12077": "v1",
    "2207.08266": "v1", "2312.05121": "v1", "2404.18794": "v1",
    "2506.13131": "v1", "2603.10425": "v1", "2606.10402": "v1",
    "2606.18984": "v1", "2608.13906": "v1",
}


def source_link(link):
    """Pin references for display without changing the historical CSV inputs."""
    if not link.startswith("https://arxiv.org/"):
        return link
    base, sep, fragment = link.partition("#")
    paper = base.split("/", 4)[-1]
    if re.search(r"v\d+$", paper):
        return link
    if paper == "1401.2022":
        # Theorem 1.1 and the explicit 71-point construction in Lemma 2.6.
        page = {"S1": 2, "S2": 6}[fragment]
        return f"https://arxiv.org/pdf/1401.2022v1#page={page}"
    if paper == "math/0501493" and fragment == "page=12":
        # The older Conway–Sloane comparison is on p. 12 of the revision.
        return base + "v2#" + fragment
    if paper not in REVISIONS:
        raise ValueError(f"Pin the cited revision of {link}")
    return base + REVISIONS[paper] + sep + fragment


def source_label(credit, link=""):
    """Keep the original attribution keys for scoring. Show revisions in citations."""
    author, sep, project = credit.partition(" · ")
    name = credit
    if sep:
        name = f"{author}, {project}" if author.endswith("et al.") else f"{author} ({project})"
    link = source_link(link)
    if not link.startswith("https://arxiv.org/"):
        return name
    paper, version = link.partition("#")[0].split("/", 4)[-1].rsplit("v", 1)
    # A reference may document somebody else's result.
    via = {
        "1410.2536": "Musin & Tarasov", "1507.03631": "Boyvalenkov et al.",
        "1803.02702": "Jenssen et al.", "1401.2022": "Bao & Ji",
    }.get(paper)
    if paper == "math/0207291" and name != "Edel, Rains & Sloane":
        via = "ERS"
    if paper == "2607.20359" and name == "Cohn / Brouwer tables":
        via = "Sun & Wang"
    if via:
        return f"{name} (via {via} v{version})"
    return f"{name} v{version}"


def contributor(credit):
    if credit in (PROJECT, JOINT):
        return TEAM
    if credit == "Carder / Kravatskiy":
        # An outside comparison assembled from two inputs, not a project release.
        return "Carder + project lift"
    return credit
