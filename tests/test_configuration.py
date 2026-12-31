"""Configuration shape validation, including partial command-line overrides."""
import json
from pathlib import Path

import pytest
import yaml

from configuration import KEYS, validate_keys
from versioning import IMAGE_REPOSITORY, read_version, resolve_container_image

ROOT = Path(__file__).resolve().parents[1]


def test_config_and_optional_tool_defaults_cover_supported_keys():
    config = yaml.safe_load((ROOT / "workflow/pipeline_defaults.yaml").read_text())
    validate_keys(config)
    for section, keys in KEYS.items():
        values = config
        for part in section.split(".") if section else []:
            values = values[part]
        assert set(values) == set(keys.split()), section
    from analysis import ANALYSIS_KEYS
    analysis = yaml.safe_load((ROOT / "config/analysis.yaml").read_text())
    assert set(analysis) <= ANALYSIS_KEYS
    validate_keys({"run_name": "c4_run1"})


@pytest.mark.parametrize("mapping", ['{0: "C₃", 1: "C₄"}', '{"0": "C₃", "1": "C₄"}'])
def test_figure_labels_use_string_state_ids_in_frozen_config(tmp_path, mapping):
    from phase_config import read_yaml

    path = tmp_path / "analysis.yaml"
    path.write_text(f"trait_state_labels: {mapping}\n")
    config = read_yaml(path)
    validate_keys(config)
    assert config["trait_state_labels"] == {"0": "C₃", "1": "C₄"}
    assert json.loads(json.dumps(config)) == config


@pytest.mark.parametrize("value", [
    ["a", "b"], {}, {0: "a"}, {0: "a", 2: "b"}, {False: "a", True: "b"},
    {0: "a", "0": "b", 1: "c"}, {0: " ", 1: "b"}, {0: "a", 1: " a "}, {0: "a", 1: 1},
])
def test_invalid_trait_state_labels(value):
    with pytest.raises(ValueError, match="trait_state_labels"):
        validate_keys({"trait_state_labels": value})


@pytest.mark.parametrize("base_key,override_key", [
    ("temporary_directory", "scratch_root"),
    ("scratch_root", "temporary_directory"),
])
def test_temporary_directory_override_takes_priority_across_config_versions(tmp_path, base_key, override_key):
    from phase_config import deep_merge, read_yaml

    base = tmp_path / "base.yaml"
    override = tmp_path / "override.yaml"
    base.write_text(yaml.safe_dump({"storage": {base_key: "auto", "keep_intermediates": False}}))
    override.write_text(yaml.safe_dump({"storage": {override_key: "workspace"}}))
    config = deep_merge(read_yaml(base), read_yaml(override))

    validate_keys(config)
    validate_keys({"storage": {"scratch_root": "workspace"}})
    assert config["storage"] == {"temporary_directory": "workspace", "keep_intermediates": False}


@pytest.mark.parametrize("value", [3193, 33090])
def test_odb_ncbi_tax_id_accepts_integer_taxonomy_ids(value):
    validate_keys({"odb": {"ncbi_tax_id": value}})


@pytest.mark.parametrize('value', [0, 0.5, 1, 0.07])
def test_alignment_occupancy_accepts_fractions(value):
    validate_keys({'alignment': {'min_sample_fraction': value}})


@pytest.mark.parametrize('value', [None, True, False, -0.1, 1.01, 50, '50%', '0.5',
                                 float('nan'), float('inf'), [], {}])
def test_alignment_occupancy_rejects_invalid_fractions(value):
    with pytest.raises(ValueError, match='alignment.min_sample_fraction'):
        validate_keys({'alignment': {'min_sample_fraction': value}})


@pytest.mark.parametrize("value", [0, 0.5, 1, 0.07])
def test_phylogeny_min_taxa_accepts_fractions(value):
    validate_keys({"phylogeny": {"min_taxa": value}})


@pytest.mark.parametrize("value", [None, True, False, -0.1, 1.01, 4, "0.5", float("nan")])
def test_phylogeny_min_taxa_rejects_invalid_fractions(value):
    with pytest.raises(ValueError, match="phylogeny.min_taxa must be a species fraction"):
        validate_keys({"phylogeny": {"min_taxa": value}})


@pytest.mark.parametrize("value", [None, True, False, 0, -1, 3193.0, "3193"])
def test_odb_ncbi_tax_id_rejects_invalid_values(value):
    with pytest.raises(ValueError, match="odb.ncbi_tax_id must be a positive integer"):
        validate_keys({"odb": {"ncbi_tax_id": value}})


@pytest.mark.parametrize("config,path", [
    ({"unknown": {}}, "unknown"),
    ({"seed": 12345}, "seed"),
    ({"odb": {"node": 33090}}, "odb.node"),
    ({"tpm": {"multimap": "split"}}, "tpm"),
    ({"phylogeny": {"dating": {"treepl": {}}}}, "phylogeny.dating.treepl"),
    ({"container_image": "auto"}, "container_image"),
    ({"inputs": {"metadata": "elsewhere/metadata.tsv"}}, "inputs"),
    ({"phylogeny": {"busco_full_dir": "elsewhere/busco"}}, "phylogeny.busco_full_dir"),
    ({"phylogeny": {"dating": {"calibrations": "elsewhere/ages.tsv"}}}, "phylogeny.dating.calibrations"),
    ({"phylogeny": {"enable": True}}, "phylogeny.enable"),
    ({"phylogeny": {"dating": {"enable": True}}}, "phylogeny.dating.enable"),
])
def test_unknown_settings_name_the_full_path(config, path):
    with pytest.raises(ValueError, match=f"unknown configuration settings: {path}"):
        validate_keys(config)


@pytest.mark.parametrize("config,section", [
    (None, "configuration"),
    ({"odb": []}, "odb"),
    ({"phylogeny": None}, "phylogeny"),
    ({"phylogeny": {"dating": False}}, "phylogeny.dating"),
])
def test_sections_require_mappings(config, section):
    with pytest.raises(ValueError, match=f"{section} must be a mapping"):
        validate_keys(config)


@pytest.mark.parametrize("value", [True, False])
def test_internal_species_list_flag_accepts_booleans(value):
    validate_keys({"selection": {"species_list": value}})


@pytest.mark.parametrize("value", [None, "input/species_list.txt", "false", 0, 1, [], {}])
def test_species_list_rejects_paths_and_nonbooleans(value):
    with pytest.raises(ValueError, match="selection.species_list must be true or false"):
        validate_keys({"selection": {"species_list": value}})


def test_analysis_rejects_seed_setting(tmp_path):
    from analysis import settings
    config = tmp_path / "analysis.yaml"
    config.write_text("seed: 12345\n")
    with pytest.raises(ValueError, match="unknown analysis settings: seed"):
        settings(ROOT, config)


def test_image_follows_version_file(tmp_path):
    (tmp_path / "VERSION").write_text("0.2.0\n")
    assert resolve_container_image(tmp_path) == f"docker://{IMAGE_REPOSITORY}:v0.2.0"
    (tmp_path / "VERSION").write_text("1.0.1\n")
    assert resolve_container_image(tmp_path) == f"docker://{IMAGE_REPOSITORY}:v1.0.1"


def test_scheduler_migration_can_retain_original_tool_image(tmp_path, monkeypatch):
    (tmp_path / 'VERSION').write_text('0.5.4\n')
    image = f'docker://{IMAGE_REPOSITORY}:v0.5.3'
    monkeypatch.setenv('PHENORADAR_FROZEN_IMAGE', image)
    assert resolve_container_image(tmp_path) == image
    monkeypatch.setenv('PHENORADAR_FROZEN_IMAGE', 'docker://unrelated/image:latest')
    with pytest.raises(ValueError, match='invalid frozen'):
        resolve_container_image(tmp_path)


def test_run_record_keeps_resolved_image_separate_from_configuration(tmp_path):
    from record_run import record
    (tmp_path / "VERSION").write_text("0.2.0\n")
    workflow = tmp_path / "workflow"
    workflow.mkdir()
    selection = tmp_path / "selection.json"
    selection.write_text("{}\n")
    output = tmp_path / "run.json"
    image = resolve_container_image(tmp_path)
    record('{"run_name": "test"}', selection, workflow, output, container_image=image)
    report = json.loads(output.read_text())
    assert report["container_image"] == image
    assert report["config"] == {"run_name": "test"}
    validate_keys(report["config"])


@pytest.mark.parametrize("version", ["", "v0.2.0", "0.2", "01.2.3", "1.2.3-rc1", "1.2.3\n2.0.0"])
def test_invalid_release_versions_fail_clearly(tmp_path, version):
    (tmp_path / "VERSION").write_text(version)
    with pytest.raises(ValueError, match="VERSION must contain"):
        read_version(tmp_path)


def test_missing_version_has_archive_instructions(tmp_path):
    with pytest.raises(ValueError, match="complete workflow checkout or release archive"):
        resolve_container_image(tmp_path)


@pytest.mark.parametrize("value", [None, "resources/odb_existing/tlight", "/data/snapshot", False])
def test_external_odb_import_setting_is_rejected(value):
    with pytest.raises(ValueError, match="unknown configuration settings: odb.existing_results"):
        validate_keys({"odb": {"existing_results": value}})


def analysis_config(trees=(), **enabled):
    return {"trait": "C4", "phylogeny": {
        "trees": list(trees),
        **{name: {"enabled": enabled.get(name, False)}
           for name in ["contrast_pairs", "dating", "taxonomy_check"]},
    }}


@pytest.mark.parametrize("trees", [[], ["all"], ["phenotyped"], ["representatives"],
                                   ["all", "phenotyped", "representatives"]])
def test_tree_selection_is_the_only_inference_switch(trees):
    from configuration import validate_analysis
    config = analysis_config(trees)
    validate_keys(config)
    validate_analysis(config, ["all"])
    if trees:
        validate_analysis(config, ["phylogeny", "phylogeny_prepare"])


@pytest.mark.parametrize("trees", [None, False, "all", ["unknown"], ["all", "all"], [["all"]]])
def test_invalid_tree_selection_is_rejected(trees):
    with pytest.raises(ValueError, match="phylogeny.trees must be a list"):
        validate_keys({"phylogeny": {"trees": trees}})


@pytest.mark.parametrize("trait", [None, False, "", "  ", "species", "contrast_pair_id"])
def test_invalid_shared_trait_is_rejected(trait):
    with pytest.raises(ValueError, match="trait"):
        validate_keys({"trait": trait})


@pytest.mark.parametrize("section", ["contrast_pairs", "dating", "taxonomy_check"])
def test_postprocessing_requires_a_selected_tree(section):
    from configuration import validate_analysis
    with pytest.raises(ValueError, match=f"phylogeny.{section}.enabled requires a nonempty"):
        validate_analysis(analysis_config(**{section: True}))


@pytest.mark.parametrize("section", ["dating", "taxonomy_check"])
def test_unsupported_representative_postprocessing_is_explicit(section):
    from configuration import validate_analysis
    with pytest.raises(ValueError, match=f"phylogeny.{section} does not yet support representatives"):
        validate_analysis(analysis_config(["representatives"], **{section: True}))


@pytest.mark.parametrize("target,section", [("contrast_pairs", "contrast_pairs"), ("timetree", "dating"),
    ("phylogeny_calibrations", "dating"), ("taxonomy_check", "taxonomy_check")])
def test_explicit_targets_cannot_enable_disabled_postprocessing(target, section):
    from configuration import validate_analysis
    with pytest.raises(ValueError, match=f"phylogeny.{section}.enabled: true"):
        validate_analysis(analysis_config(["all"]), [target])
    validate_analysis(analysis_config(["all"], **{section: True}), [target])


@pytest.mark.parametrize("trees,target,expected", [
    ([], "phylogeny", "requires a nonempty phylogeny.trees"),
    (["all"], "contrast_pairs", "phylogeny.contrast_pairs.enabled: true"),
])
def test_snakefile_rejects_conflicting_targets_before_execution(workflow_project, trees, target, expected):
    import os
    import shutil
    import subprocess
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    override = workflow_project / "override.yaml"
    override.write_text(yaml.safe_dump(analysis_config(trees)))
    result = subprocess.run([snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"),
                             "--configfile", str(override), "--dry-run", "--", target],
                            cwd=workflow_project, text=True, capture_output=True,
                            env={**os.environ, "XDG_CACHE_HOME": str(workflow_project / "cache")})
    output = result.stdout + result.stderr
    assert result.returncode != 0 and expected in output, output
    assert not (workflow_project / "results").exists()


@pytest.mark.parametrize("trees,target", [
    ([], "phylogeny/all/species_tree.nwk"),
    (["representatives"], "phylogeny/all/species_tree.nwk"),
    (["all"], "phylogeny/representatives/species_tree.nwk"),
    (["all"], "phylogeny/all/contrast/contrast_pairs.tsv"),
    (["representatives"], "phylogeny/representatives/contrast/contrast_pairs.tsv"),
    (["all"], "phylogeny/all/dating/species_tree.dated.nwk"),
    (["all"], "phylogeny/all/taxonomy_check"),
])
def test_output_targets_cannot_schedule_unselected_trees_or_disabled_steps(workflow_project, trees, target):
    import os
    import shutil
    import subprocess
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    override = workflow_project / "override.yaml"
    override.write_text(yaml.safe_dump({"run_name": "test", **analysis_config(trees)}))
    result = subprocess.run([snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"),
                             "--configfile", str(override), "--dry-run", "--", f"results/test/{target}"],
                            cwd=workflow_project, text=True, capture_output=True,
                            env={**os.environ, "XDG_CACHE_HOME": str(workflow_project / "cache")})
    output = result.stdout + result.stderr
    assert result.returncode != 0 and "MissingRuleException" in output, output
    assert not (workflow_project / "results").exists()


@pytest.mark.parametrize("value", ["auto", "Basal_species", ["Basal_A", "Basal_B"]])
def test_basal_group_settings(value):
    validate_keys({"phylogeny": {"outgroup": value}})


@pytest.mark.parametrize("value", [None, [], ["A", "A"], ["auto"], ["A", None]])
def test_invalid_basal_group_settings(value):
    with pytest.raises(ValueError, match="phylogeny.outgroup"):
        validate_keys({"phylogeny": {"outgroup": value}})


@pytest.mark.parametrize("value", [None, 1, 500])
def test_max_markers_accepts_positive_integers_or_null(value):
    validate_keys({"phylogeny": {"max_markers": value}})


@pytest.mark.parametrize("value", [True, False, 0, -1, 1.5, "500", "null", [], {}])
def test_max_markers_rejects_invalid_limits(value):
    with pytest.raises(ValueError, match="phylogeny.max_markers must be a positive integer or null"):
        validate_keys({"phylogeny": {"max_markers": value}})


def test_snakefile_accepts_null_marker_limit(workflow_project):
    import os
    import shutil
    import subprocess
    snakemake = os.environ.get("SNAKEMAKE_BIN") or shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake required")
    override = workflow_project / "override.yaml"
    override.write_text("phylogeny:\n  max_markers: null\n")
    result = subprocess.run([snakemake, "--snakefile", str(ROOT / "workflow/Snakefile"),
                             "--configfile", str(override), "--list-rules"],
                            cwd=workflow_project, text=True, capture_output=True,
                            env={**os.environ, "XDG_CACHE_HOME": str(workflow_project / "cache")})
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert "plan_phylogeny" in output, output
