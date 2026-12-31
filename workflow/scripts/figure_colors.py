"""Shared labels and colors for tree figures and QC histograms."""

HISTOGRAM_BAR_COLOR = "#596D80"
HISTOGRAM_THRESHOLD_COLOR = "#AC421C"

TAXONOMY_COLORS = {"Candidate": "#AC421C", "Protected": "#206296",
                   "Other": "#A2A7AC", "Missing": "#E9EBED"}
TAXONOMY_LABELS = {"Candidate": "Isolated mismatch", "Protected": "Clustered mismatch",
                   "Other": "Not flagged", "Missing": "Unassigned"}

BINARY_TRAIT_COLORS = {"0": "#293449", "1": "#00865F"}
MISSING_TRAIT_COLOR = "#CBD0D6"
MISSING_TRAIT_EDGE_COLOR = "#737D89"

CONTRAST_PAIR_COLOR = "#BE5A27"
PHYLOGENETIC_BLOCK_COLOR = "#777777"
PHYLOGENETIC_BLOCK_BACKGROUND = "#F3F3F3"


def normalize_trait_state_labels(value):
    """Accept integer or string YAML keys and keep state IDs stable across JSON and TSV."""
    if value is None:
        return None
    if (not isinstance(value, dict) or len(value) != 2
            or {str(key) for key in value} != {"0", "1"}):
        raise ValueError("trait_state_labels must be null or a mapping with keys 0 and 1")
    labels = {}
    for key, label in value.items():
        if not isinstance(label, str) or not label.strip() or not label.isprintable():
            raise ValueError(f"trait_state_labels[{key}] must be a nonempty single-line string")
        labels[str(key)] = label.strip()
    if labels["0"] == labels["1"]:
        raise ValueError("trait_state_labels must give the two states different labels")
    return labels
