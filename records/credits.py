"""Keep individual bylines in the chronology and group them in the standings."""

PROJECT = "Alexey Kravatskiy"
JOINT = "Cohn / Kravatskiy / Lindow"
TEAM = "This project"


def contributor(credit):
    if credit in (PROJECT, JOINT):
        return TEAM
    if credit == "Carder / Kravatskiy":
        # An outside comparison assembled from two inputs, not a project release.
        return "Carder + project lift"
    return credit
