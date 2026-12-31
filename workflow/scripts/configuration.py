"""Accepted configuration keys, including optional tool-specific overrides."""
KEYS = {
    "": "run_name selection translation odb alignment kegg phylogeny storage "
        "trait trait_state_labels exclude_species input_root build_manifest translation_cache expression_cache "
        "output_root work_root log_root taxonomy_db",
    "storage": "keep_intermediates temporary_directory compact_logs max_bytes max_inodes interval_seconds "
               "scratch_min_free_bytes scratch_min_free_inodes scratch_max_bytes scratch_max_inodes "
               "scratch_reserve_bytes scratch_reserve_inodes allow_shared_scratch "
               "start_fraction stop_fraction series_max_bytes task_limits projection_factor",
    "selection": "completeness_threshold species_list",
    "translation": "table",
    "odb": "ncbi_tax_id incremental cache_dir chunk_size version",
    "alignment": "enabled min_sample_fraction trimal_mode",
    "kegg": "enabled ambiguity",
    "phylogeny": "trees lineage "
        "outgroup rooting_guide max_markers min_protein_length max_unknown_fraction "
        "min_taxa trimal_mode dating contrast_pairs taxonomy_check",
    "phylogeny.dating": "enabled calibration_source",
    "phylogeny.contrast_pairs": "enabled",
    "phylogeny.taxonomy_check": "enabled ranks exclude_ranks plots",
}


def normalize_storage_directory(storage):
    """Read the old key, including when a legacy override is merged with new defaults."""
    if not isinstance(storage, dict) or "scratch_root" not in storage:
        return storage
    normalized = dict(storage)
    normalized["temporary_directory"] = normalized.pop("scratch_root")
    return normalized


def without_trait_encoding(config):
    if not isinstance(config, dict) or "trait_encoding" not in config:
        return config
    if config["trait_encoding"] is not None:
        raise ValueError("trait_encoding has been removed; use 0, 1 or a blank in the species trait table")
    return {key: value for key, value in config.items() if key != "trait_encoding"}


def validate_keys(config):
    """Reject unknown keys and malformed sections before building the DAG."""
    config = without_trait_encoding(config)
    for section, keys in KEYS.items():
        values = config
        for part in section.split(".") if section else []:
            values = values.get(part, {})
        if not isinstance(values, dict):
            raise ValueError(f"{section or 'configuration'} must be a mapping")
        if section == "storage":
            values = normalize_storage_directory(values)
        unknown = sorted(set(values) - set(keys.split()), key=str)
        if unknown:
            paths = [f"{section}.{key}" if section else str(key) for key in unknown]
            raise ValueError("unknown configuration settings: " + ", ".join(paths))
    if "species_list" in config.get("selection", {}) and type(config["selection"]["species_list"]) is not bool:
        raise ValueError("selection.species_list must be true or false; true reads input/species_list.txt")
    if "input_root" in config and (not isinstance(config["input_root"], str) or not config["input_root"].strip()):
        raise ValueError("input_root must be a directory")
    for key in ("output_root", "work_root", "log_root", "expression_cache"):
        value = config.get(key)
        if value is not None and (not isinstance(value, str) or not value.strip()):
            raise ValueError(f"{key} must be null or a directory")
    if config.get('taxonomy_db') is not None and (not isinstance(config['taxonomy_db'], str) or not config['taxonomy_db'].strip()):
        raise ValueError('taxonomy_db must be null or a SQLite path')
    if type(config.get("storage", {}).get("keep_intermediates", False)) is not bool:
        raise ValueError("storage.keep_intermediates must be true or false")
    from storage_runtime import settings as storage_settings
    storage_settings(config.get('storage', {}))
    from alignment_selection import validate_fraction
    validate_fraction(config.get('alignment', {}).get('min_sample_fraction', 0.5))
    trimal_mode = config.get('alignment', {}).get('trimal_mode', 'gappyout')
    if not isinstance(trimal_mode, str) or trimal_mode not in {'gappyout', 'automated1', 'none'}:
        raise ValueError('alignment.trimal_mode must be gappyout, automated1 or none')
    odb = config.get("odb", {})
    from odb_settings import validate as validate_odb
    validate_odb(odb)
    if "ncbi_tax_id" in odb and (type(odb["ncbi_tax_id"]) is not int or odb["ncbi_tax_id"] < 1):
        raise ValueError("odb.ncbi_tax_id must be a positive integer")
    if type(odb.get("incremental", False)) is not bool:
        raise ValueError("odb.incremental must be true or false")
    if type(odb.get("chunk_size", 50)) is not int or odb.get("chunk_size", 50) < 1:
        raise ValueError("odb.chunk_size must be a positive integer")
    if not isinstance(odb.get("cache_dir", "resources/odb_cache"), str) or not odb.get("cache_dir", "resources/odb_cache").strip():
        raise ValueError("odb.cache_dir must be a directory")
    from figure_colors import normalize_trait_state_labels
    normalize_trait_state_labels(config.get("trait_state_labels"))
    if "trait" in config:
        trait = config["trait"]
        if not isinstance(trait, str) or not trait.strip():
            raise ValueError("trait must name a column in input/species_trait.tsv")
        if (trait in {"species", "role", "group", "trait_clade_id", "representative", "is_representative",
                      "n_species_in_group", "n_samples_in_group", "n_species_in_trait_clade",
                      "n_samples_in_trait_clade", "species_id", "contrast_pair_id",
                      "phylogenetic_block_id", "expanded_pair_clade_id"}
                or trait.startswith(("contrast_pair_id_", "phylogenetic_block_id_", "expanded_pair_clade_id_"))):
            raise ValueError("trait conflicts with a reserved output column")
    phylogeny = config.get("phylogeny", {})
    guide = phylogeny.get("rooting_guide")
    if guide is not None and (not isinstance(guide, str) or not guide.strip()):
        raise ValueError("phylogeny.rooting_guide must be a Newick file path or null")
    if "min_taxa" in phylogeny:
        fraction = phylogeny["min_taxa"]
        if type(fraction) not in {int, float} or not 0 <= fraction <= 1:
            raise ValueError("phylogeny.min_taxa must be a species fraction from 0 to 1, e.g. 0.5 for 50%")
    max_markers = phylogeny.get("max_markers")
    if max_markers is not None and (type(max_markers) is not int or max_markers <= 0):
        raise ValueError("phylogeny.max_markers must be a positive integer or null")
    if "taxonomy_check" in phylogeny:
        from taxonomy_check import validate_settings
        validate_settings(phylogeny["taxonomy_check"])
    if "trees" in phylogeny:
        trees = phylogeny["trees"]
        if (not isinstance(trees, list)
                or any(not isinstance(t, str) or t not in {"all", "phenotyped", "representatives"} for t in trees)
                or len(trees) != len(set(trees))):
            raise ValueError("phylogeny.trees must be a list of all, phenotyped, representatives, without duplicates; [] disables inference")
    if "outgroup" in phylogeny:
        value = phylogeny["outgroup"]
        if not (isinstance(value, str) and value.strip() or isinstance(value, list) and value
                and all(isinstance(n, str) and n.strip() and n != "auto" for n in value)
                and len(value) == len(set(value))):
            raise ValueError("phylogeny.outgroup must be auto, an ID or a nonempty list of distinct IDs")
    for name in ["contrast_pairs", "dating", "taxonomy_check"]:
        if "enabled" in phylogeny.get(name, {}) and type(phylogeny[name]["enabled"]) is not bool:
            raise ValueError(f"phylogeny.{name}.enabled must be true or false")
    if phylogeny.get("dating", {}).get("calibration_source", "angiocal") not in ("angiocal", "timetree"):
        raise ValueError("phylogeny.dating.calibration_source must be angiocal or timetree")


def validate_analysis(config, targets=()):
    """Validate the resolved analysis and explicitly requested public targets."""
    phylogeny = config["phylogeny"]
    trees = phylogeny["trees"]
    for name in ["contrast_pairs", "dating", "taxonomy_check"]:
        if phylogeny[name]["enabled"] and not trees:
            raise ValueError(f"phylogeny.{name}.enabled requires a nonempty phylogeny.trees")
    if "representatives" in trees:
        for name in ["dating", "taxonomy_check"]:
            if phylogeny[name]["enabled"]:
                raise ValueError(f"phylogeny.{name} does not yet support representatives; use a separate all/phenotyped analysis")
    for target in targets:
        if target in {"phylogeny", "phylogeny_prepare", "phylogeny_calibrations", "timetree", "taxonomy_check", "contrast_pairs"}:
            if not trees:
                raise ValueError(f"target {target} requires a nonempty phylogeny.trees")
            section = {"contrast_pairs": "contrast_pairs", "timetree": "dating",
                       "phylogeny_calibrations": "dating", "taxonomy_check": "taxonomy_check"}.get(target)
            if section and not phylogeny[section]["enabled"]:
                raise ValueError(f"target {target} requires phylogeny.{section}.enabled: true; targets do not override configuration")
