"""Unit tests for Stage 2 growth medium configuration, baseline FBA, and Phase 3 stubs.

All simulation tests use small synthetic COBRApy models in ``tmp_path`` and never
depend on external network calls.
"""

from __future__ import annotations

import csv
from pathlib import Path
import sys

from cobra import Metabolite, Model, Reaction
import pytest

from ecoli_project.simulation import (
    GrowthCondition,
    KnockoutResult,
    apply_growth_condition,
    build_lb_condition,
    build_m9_glucose_condition,
    get_standard_growth_conditions,
    predict_gpr_baseline_essentiality,
    run_fba,
    run_single_gene_knockouts,
    validate_baseline_growth_conditions,
)

_SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS_DIR))

from configure_growth_media import run_stage2_media_setup


def _build_synthetic_media_model() -> Model:
    """Create a minimal balanced synthetic model with glucose and amino-acid routes."""
    model = Model("SYNTH_MEDIA")
    glc_e = Metabolite("glc__D_e", compartment="e")
    ala_e = Metabolite("ala__L_e", compartment="e")
    o2_e = Metabolite("o2_e", compartment="e")
    pyr_c = Metabolite("pyr_c", compartment="c")
    bio_c = Metabolite("bio_c", compartment="c")

    ex_glc = Reaction("EX_glc__D_e", lower_bound=-10.0, upper_bound=1000.0)
    ex_glc.add_metabolites({glc_e: -1.0})

    ex_ala = Reaction("EX_ala__L_e", lower_bound=0.0, upper_bound=1000.0)
    ex_ala.add_metabolites({ala_e: -1.0})

    ex_o2 = Reaction("EX_o2_e", lower_bound=-1000.0, upper_bound=1000.0)
    ex_o2.add_metabolites({o2_e: -1.0})

    glc_use = Reaction("GLC_USE", lower_bound=0.0, upper_bound=1000.0)
    glc_use.add_metabolites({glc_e: -1.0, o2_e: -1.0, pyr_c: 2.0})

    ala_use = Reaction("ALA_USE", lower_bound=0.0, upper_bound=1000.0)
    ala_use.add_metabolites({ala_e: -1.0, o2_e: -0.5, pyr_c: 1.0})

    biomass = Reaction("BIOMASS_SYNTH", lower_bound=0.0, upper_bound=1000.0)
    biomass.add_metabolites({pyr_c: -1.0, bio_c: 1.0})

    dm_bio = Reaction("DM_bio_c", lower_bound=0.0, upper_bound=1000.0)
    dm_bio.add_metabolites({bio_c: -1.0})

    model.add_reactions([ex_glc, ex_ala, ex_o2, glc_use, ala_use, biomass, dm_bio])
    model.objective = "BIOMASS_SYNTH"
    return model


def test_simulation_module_imports() -> None:
    assert callable(apply_growth_condition)
    assert callable(run_fba)
    assert callable(run_single_gene_knockouts)
    assert callable(predict_gpr_baseline_essentiality)


def test_growth_condition_and_knockout_result_dataclasses() -> None:
    # Synthetic configuration structure for unit testing dataclass fields only
    condition = GrowthCondition(
        name="synthetic_minimal_glucose",
        description="Synthetic test condition (not a biological simulation).",
        exchange_bounds={"EX_glc__D_e": (-10.0, 1000.0)},
    )
    result = KnockoutResult(
        gene_id="b0001",
        condition=condition.name,
        wildtype_growth=0.85,
        mutant_growth=0.0,
        relative_growth=0.0,
        solver_status="optimal",
    )
    assert condition.name == "synthetic_minimal_glucose"
    assert result.relative_growth == 0.0


def test_empty_condition_name_raises_value_error() -> None:
    invalid_condition = GrowthCondition(name="", description="invalid", exchange_bounds={})
    with pytest.raises(ValueError):
        apply_growth_condition(model=None, condition=invalid_condition)

    with pytest.raises(ValueError):
        run_single_gene_knockouts(model=None, condition=invalid_condition)


def test_standard_medium_builders_and_validation() -> None:
    m9 = build_m9_glucose_condition()
    lb = build_lb_condition()
    standards = get_standard_growth_conditions()

    assert set(standards.keys()) == {"M9_glucose_aerobic", "LB_aerobic"}
    assert m9.exchange_bounds["EX_glc__D_e"] == (-10.0, 1000.0)
    assert m9.exchange_bounds["EX_o2_e"] == (-1000.0, 1000.0)
    assert len(m9.exchange_bounds) == 24

    assert "EX_glc__D_e" not in lb.exchange_bounds
    assert lb.exchange_bounds["EX_ala__L_e"] == (-2.0, 1000.0)
    assert lb.exchange_bounds["EX_thm_e"] == (-0.5, 1000.0)
    assert len(lb.exchange_bounds) == 66

    with pytest.raises(ValueError):
        build_m9_glucose_condition(glucose_uptake=0.0)
    with pytest.raises(ValueError):
        build_lb_condition(amino_acid_uptake=-1.0)


def test_apply_growth_condition_immutability_and_error_handling() -> None:
    model = _build_synthetic_media_model()
    original_ala_bounds = model.reactions.get_by_id("EX_ala__L_e").bounds

    cond_rich = GrowthCondition(
        name="synthetic_rich",
        description="Synthetic alanine + oxygen without glucose",
        exchange_bounds={"EX_ala__L_e": (-3.0, 1000.0), "EX_o2_e": (-1000.0, 1000.0)},
    )
    configured = apply_growth_condition(model, cond_rich, close_other_exchanges=True)

    # Original model must remain untouched
    assert model.reactions.get_by_id("EX_ala__L_e").bounds == original_ala_bounds
    assert model.reactions.get_by_id("EX_glc__D_e").lower_bound == -10.0

    # Configured model applies requested bounds and closes unlisted exchanges
    assert configured.reactions.get_by_id("EX_ala__L_e").bounds == (-3.0, 1000.0)
    assert configured.reactions.get_by_id("EX_glc__D_e").lower_bound == 0.0

    fba_res = run_fba(configured)
    assert fba_res["optimization_status"] == "optimal"
    assert fba_res["supports_positive_growth"] is True
    assert fba_res["objective_value"] == pytest.approx(3.0)

    # Unknown reaction ID or invalid bounds raise ValueError
    with pytest.raises(ValueError):
        apply_growth_condition(
            model,
            GrowthCondition("bad_rxn", "missing", {"EX_missing_e": (-1.0, 1000.0)}),
        )
    with pytest.raises(ValueError):
        apply_growth_condition(
            model,
            GrowthCondition("bad_bounds", "lb>ub", {"EX_glc__D_e": (5.0, 1.0)}),
        )


def test_validate_baseline_conditions_and_stage2_outputs(tmp_path: Path) -> None:
    model = _build_synthetic_media_model()
    conditions = {
        "M9_synth": GrowthCondition(
            name="M9_synth",
            description="Synthetic glucose medium",
            exchange_bounds={"EX_glc__D_e": (-5.0, 1000.0), "EX_o2_e": (-1000.0, 1000.0)},
            nutrient_categories={"EX_glc__D_e": "carbon_source", "EX_o2_e": "oxygen"},
        ),
        "LB_synth": GrowthCondition(
            name="LB_synth",
            description="Synthetic amino acid medium",
            exchange_bounds={"EX_ala__L_e": (-4.0, 1000.0), "EX_o2_e": (-1000.0, 1000.0)},
            nutrient_categories={"EX_ala__L_e": "amino_acid", "EX_o2_e": "oxygen"},
        ),
    }

    res = validate_baseline_growth_conditions(model, conditions=conditions)
    assert res["M9_synth"]["summary"]["wildtype_growth_rate_per_h"] == pytest.approx(10.0)
    assert res["LB_synth"]["summary"]["wildtype_growth_rate_per_h"] == pytest.approx(4.0)

    # Also verify Stage 2 output writer on a synthetic model matching standard M9/LB IDs?
    # Here we test validate_baseline_growth_conditions + run_stage2_media_setup indirectly via monkeypatch or direct helper:
    model_path = tmp_path / "synth.xml"
    model_path.write_text("<sbml/>", encoding="utf-8")
    # Build minimal model containing all standard exchange IDs? Easier: pass custom conditions via monkeypatch
    import configure_growth_media as cgm

    orig_fn = cgm.validate_baseline_growth_conditions
    cgm.validate_baseline_growth_conditions = lambda m: orig_fn(m, conditions=conditions)
    try:
        out = run_stage2_media_setup(
            model=model,
            model_path=model_path,
            tables_dir=tmp_path / "tables",
            reports_dir=tmp_path / "reports",
        )
    finally:
        cgm.validate_baseline_growth_conditions = orig_fn

    for p_str in out["outputs"].values():
        p = Path(p_str)
        assert p.is_file() and p.stat().st_size > 0

    with Path(out["outputs"]["wildtype_baseline_growth_csv"]).open("r", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 2
