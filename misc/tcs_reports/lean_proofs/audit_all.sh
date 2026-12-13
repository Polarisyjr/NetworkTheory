#!/usr/bin/env bash
set -euo pipefail
source /mnt/raid0/Jirong/icml/lean_accel/env.sh
cd /mnt/raid0/Jirong/icml/lean_accel/bench

DIR="/mnt/raid0/Jirong/icml/TCS_Network/lean_proofs"

echo "=== 1. Checking zero sorry / axiom declarations ==="
if grep -rnE '\b(sorry|admit|axiom)\b' "$DIR"/*.lean; then
  echo "FAIL: found sorry/admit/axiom!"
  exit 1
else
  echo "PASS: zero sorry/admit/axiom occurrences across all .lean files."
fi

echo "=== 2. Full Lean 4.15.0 + Mathlib type-checking ==="
for f in L1IPM_Witness.lean LinearRouting_MinRatio.lean RecursionTradeoff_Barriers.lean ExpanderMatching_HopcroftKarp.lean FlatTrie_Linearity.lean Round1_DualTrack_Theorems.lean M1_0_RandomWalkOverlay.lean M1_0_AuditClosure.lean Round2_Track1_Track2.lean Round3_Uncertainty_And_Proxy.lean Stage2A_LazyOffset_Hodge.lean Stage2A2_ShiftAndCutDichotomy.lean Stage2A2b_HodgeL1_L2Sampling.lean Stage2A2b_MartingaleCycleExtraction.lean Stage2A_EpochSnapshot_Complete.lean Stage2B_WeightedBarriers_And_Freezing.lean Stage2B_RecourseWall_And_Teleport.lean Stage2B_CoreCutDecomp_Positive.lean Stage2B_MultiscaleUnfolding_Gap12.lean Stage2B_BridgePromotion_WeightedShift.lean Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean Stage2B_RealIPM_SnakeRefutation.lean Stage2B_2EdgeCut_Cancellation.lean Stage3_BoundedSlack_GeneralGraph_IPM.lean Stage3_RackeSherman_BatchOracle.lean Stage3_BatchLinfIPM_UnboundedSlack.lean Stage2B_DetourGuarded_Swap_Dichotomy.lean Stage3_Hybrid_Sherman_Laplacian.lean Stage3_BoxQuad_FourWaySeparation.lean Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean Stage3_BoundedTreewidth_TropicalL1IPM.lean Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean; do
  echo -n "Checking $f ... "
  lake env lean "$DIR/$f"
  echo "OK"
done

echo "=== 3. Printing exact axiom dependencies for all main theorems ==="
python3 - << 'PY'
from pathlib import Path
import subprocess

dir_p = Path("/mnt/raid0/Jirong/icml/TCS_Network/lean_proofs")
files = [
    ("L1IPM_Witness.lean", [
        "TCSNetwork.L1IPM.edge_barrier_identity",
        "TCSNetwork.L1IPM.l1_ipm_witness_ratio",
        "TCSNetwork.L1IPM.l1_ipm_step_progress",
    ]),
    ("LinearRouting_MinRatio.lean", [
        "TCSNetwork.LinearRouting.fundamental_circulation_conservation",
        "TCSNetwork.LinearRouting.exact_linear_circulation_decomp",
        "TCSNetwork.LinearRouting.exact_gradient_linearity",
        "TCSNetwork.LinearRouting.mediant_min_ratio_existence",
        "TCSNetwork.LinearRouting.non_splittability_identity",
    ]),
    ("RecursionTradeoff_Barriers.lean", [
        "TCSNetwork.Barriers.same_scale_recursion_lower_bound",
        "TCSNetwork.Barriers.doubly_exponential_polylog_stretch",
        "TCSNetwork.Barriers.l2_heavy_hitter_tradeoff",
        "TCSNetwork.Barriers.elementwise_umv_gap_cap",
    ]),
    ("ExpanderMatching_HopcroftKarp.lean", [
        "TCSNetwork.ExpanderMatching.expander_layer_growth",
        "TCSNetwork.ExpanderMatching.expander_forced_intersection",
    ]),
    ("FlatTrie_Linearity.lean", [
        "TCSNetwork.FlatTrie.flat_trie_flow_conservation",
        "TCSNetwork.FlatTrie.flat_trie_routes_uv",
        "TCSNetwork.FlatTrie.flat_trie_lca_cancellation",
    ]),
    ("Round1_DualTrack_Theorems.lean", [
        "TCSNetwork.Round1.merge_only_star_of_segments_obstruction",
        "TCSNetwork.Round1.star_topological_recourse_flip",
        "TCSNetwork.Round1.approx_to_exact_flow_rounds",
        "TCSNetwork.Round1.short_path_pigeonhole_and_blocking",
    ]),
    ("M1_0_RandomWalkOverlay.lean", [
        "TCSNetwork.M1_0.tree_subtree_volume_sum",
        "TCSNetwork.M1_0.average_subtree_volume_bound",
        "TCSNetwork.M1_0.stationary_edge_hit_expectation",
        "TCSNetwork.M1_0.m1_0_expected_repair_work_bound",
        "TCSNetwork.M1_0.overlay_lifted_routing_conservation",
    ]),
    ("M1_0_AuditClosure.lean", [
        "TCSNetwork.M1_0_Audit.sn_exchangeability_fixed_pair_bound",
        "TCSNetwork.M1_0_Audit.vertex_splitting_conductance_preservation",
        "TCSNetwork.M1_0_Audit.per_round_rounding_exact_unit_flow",
    ]),
    ("Round2_Track1_Track2.lean", [
        "TCSNetwork.Round2.m1_0_exact_gradient_update_work",
        "TCSNetwork.Round2.single_tree_root_pigeonhole_barrier",
        "TCSNetwork.Round2.directed_lc_expander_dilution_barrier",
        "TCSNetwork.Round2.mwu_long_path_weight_increment_bound",
    ]),
    ("Round3_Uncertainty_And_Proxy.lean", [
        "TCSNetwork.Round3.linear_routing_uncertainty_principle",
        "TCSNetwork.Round3.length_normalized_proxy_valid_and_complete",
        "TCSNetwork.Round3.scale_geometric_sum_no_blowup",
    ]),
    ("Stage2A_LazyOffset_Hodge.lean", [
        "TCSNetwork.Stage2A.threshold_linearization_iff",
        "TCSNetwork.Stage2A.group_heap_top_equiv",
        "TCSNetwork.Stage2A.one_level_heavy_light_sqrt_tradeoff",
        "TCSNetwork.Stage2A.hodge_pythagorean_anti_cancellation",
    ]),
    ("Stage2A2_ShiftAndCutDichotomy.lean", [
        "TCSNetwork.Stage2A2.umv_symmetric_gap_bound",
        "TCSNetwork.Stage2A2.umv_gap_two_achievable",
        "TCSNetwork.Stage2A2.telescoping_sum_pigeonhole",
        "TCSNetwork.Stage2A2.ell_inf_shift_case1_approx",
        "TCSNetwork.Stage2A2.ell_inf_shift_case2_approx",
        "TCSNetwork.Stage2A2.cut_potential_l1_drop",
    ]),
    ("Stage2A2b_HodgeL1_L2Sampling.lean", [
        "TCSNetwork.Stage2A2b.hodge_linf_operator_bound",
        "TCSNetwork.Stage2A2b.lazy_walk_l1_tail_bound",
        "TCSNetwork.Stage2A2b.l1_ipm_hodge_l2_lower_bound",
        "TCSNetwork.Stage2A2b.l2_sampling_anti_noise_hit_prob",
    ]),
    ("Stage2A2b_MartingaleCycleExtraction.lean", [
        "TCSNetwork.Stage2A2bMartingale.l1_ipm_end_to_end_hodge_l2_bound",
        "TCSNetwork.Stage2A2bMartingale.scale_free_l2_sampling_mass",
        "TCSNetwork.Stage2A2bMartingale.l2_weighted_markov_calm_edges",
        "TCSNetwork.Stage2A2bMartingale.union_bound_good_and_calm_half_mass",
        "TCSNetwork.Stage2A2bMartingale.signed_paley_zygmund_cycle_hit",
        "TCSNetwork.Stage2A2bMartingale.martingale_orthogonality_second_moment",
    ]),
    ("Stage2A_EpochSnapshot_Complete.lean", [
        "TCSNetwork.Stage2AEpochSnapshot.l2_prob_tv_drift_bound",
        "TCSNetwork.Stage2AEpochSnapshot.snapshot_mass_preservation",
        "TCSNetwork.Stage2AEpochSnapshot.holder_l2_sq_le_linf_mul_l1",
        "TCSNetwork.Stage2AEpochSnapshot.clamped_ipm_step_relative_gap_bound",
        "TCSNetwork.Stage2AEpochSnapshot.epoch_amortized_total_work",
    ]),
    ("Stage2B_WeightedBarriers_And_Freezing.lean", [
        "TCSNetwork.Stage2B.weighted_barrier_grad_bounded",
        "TCSNetwork.Stage2B.weighted_barrier_derivative_freezes",
        "TCSNetwork.Stage2B.stage2B_unweighted_l2_sampling_collapse",
        "TCSNetwork.Stage2B.stage2B_length_weighted_sampling_collapse",
        "TCSNetwork.Stage2B.weighted_expander_suppresses_heavy_edges",
        "TCSNetwork.Stage2B.weighted_hodge_l1_norm_sqrt_n_separation",
    ]),
    ("Stage2B_RecourseWall_And_Teleport.lean", [
        "TCSNetwork.Stage2BWall.universal_beta_d_log_product_wall",
        "TCSNetwork.Stage2BWall.doubly_exp_rebuild_sqrt_wall",
        "TCSNetwork.Stage2BWall.cut_teleportation_signal_identity",
        "TCSNetwork.Stage2BWall.small_slack_length_doubling_steps",
    ]),
    ("Stage2B_CoreCutDecomp_Positive.lean", [
        "TCSNetwork.Stage2BPositive.witness_core_external_exact_decomp",
        "TCSNetwork.Stage2BPositive.cut_routing_length_bound",
        "TCSNetwork.Stage2BPositive.superscale_no_multiplicative_blowup",
    ]),
    ("Stage2B_MultiscaleUnfolding_Gap12.lean", [
        "TCSNetwork.Stage2BMultiscale.lifted_circulation_exact_ratio",
        "TCSNetwork.Stage2BMultiscale.multiscale_unfolded_diameter_bound",
        "TCSNetwork.Stage2BMultiscale.multiscale_union_tree_witness_load",
    ]),
    ("Stage2B_BridgePromotion_WeightedShift.lean", [
        "TCSNetwork.Stage2BBridgeShift.weighted_ball_potential_bridge_promotion",
        "TCSNetwork.Stage2BBridgeShift.weighted_telescoping_mediant_pigeonhole",
        "TCSNetwork.Stage2BBridgeShift.weighted_euler_shift_case1_approx",
        "TCSNetwork.Stage2BBridgeShift.weighted_euler_shift_case2_approx",
    ]),
    ("Stage2B_MSFSwap_Cascade_And_L1Oblivious.lean", [
        "TCSNetwork.Stage2BPhase3.msf_swap_stretch_cascade_bound",
        "TCSNetwork.Stage2BPhase3.l1_oblivious_projection_optimality",
        "TCSNetwork.Stage2BPhase3.ipm_total_length_doubling_budget",
    ]),
    ("Stage2B_RealIPM_SnakeRefutation.lean", [
        "TCSNetwork.Stage2BSnakeRefutation.central_path_length_separation",
        "TCSNetwork.Stage2BSnakeRefutation.snake_mst_column_detour_sqrt_n",
    ]),
    ("Stage2B_2EdgeCut_Cancellation.lean", [
        "TCSNetwork.Stage2BTwoEdgeCut.two_edge_cut_zero_potential_pairing",
        "TCSNetwork.Stage2BTwoEdgeCut.short_loop_two_edge_cut_promotion_blowup",
        "TCSNetwork.Stage2BTwoEdgeCut.general_cut_zero_net_flow_blindness",
    ]),
    ("Stage3_BoundedSlack_GeneralGraph_IPM.lean", [
        "TCSNetwork.Stage3BoundedGeneralGraph.frozen_circulation_signal_preservation",
        "TCSNetwork.Stage3BoundedGeneralGraph.case1_case2_cost_ratio_dichotomy",
        "TCSNetwork.Stage3BoundedGeneralGraph.reverse_markov_bounded_ratio_hit_prob",
        "TCSNetwork.Stage3BoundedGeneralGraph.scale_free_relative_taylor_error_inv_sq",
        "TCSNetwork.Stage3BoundedGeneralGraph.cycle_relative_taylor_error_hop_independent",
        "TCSNetwork.Stage3BoundedGeneralGraph.amortized_relative_recenterings_budget",
    ]),
    ("Stage3_RackeSherman_BatchOracle.lean", [
        "TCSNetwork.Stage3RackeSherman.racke_adjoint_dual_preconditioner",
        "TCSNetwork.Stage3RackeSherman.laminar_cut_matrix_unit_row_sum",
        "TCSNetwork.Stage3RackeSherman.exact_cancellation_rounding_three_quarters",
        "TCSNetwork.Stage3RackeSherman.sherman_area_convexity_polylog_iters",
    ]),
    ("Stage3_BatchLinfIPM_UnboundedSlack.lean", [
        "TCSNetwork.Stage3BatchLinfIPM.batch_linf_step_potential_drop",
        "TCSNetwork.Stage3BatchLinfIPM.cycle_capping_feasibility_and_no_escape_opt_bound",
        "TCSNetwork.Stage3BatchLinfIPM.equilibrium_oscillation_dilution_wall",
        "TCSNetwork.Stage3BatchLinfIPM.l1_threshold_restores_constant_step",
    ]),
    ("Stage2B_DetourGuarded_Swap_Dichotomy.lean", [
        "TCSNetwork.Stage2BDetourGuarded.strict_detour_guarded_swap_monotone",
        "TCSNetwork.Stage2BDetourGuarded.anisotropic_grid_strict_swap_deadlock",
        "TCSNetwork.Stage2BDetourGuarded.spiral_triangle_cascade_stretch_blowup",
    ]),
    ("Stage3_Hybrid_Sherman_Laplacian.lean", [
        "TCSNetwork.Stage3HybridShermanLaplacian.weighted_hodge_linf_strictly_above_alpha",
        "TCSNetwork.Stage3HybridShermanLaplacian.laplacian_step_constant_max_edge_speed_and_drop",
        "TCSNetwork.Stage3HybridShermanLaplacian.hybrid_kills_equilibrium_oscillation",
    ]),
    ("Stage3_BoxQuad_FourWaySeparation.lean", [
        "TCSNetwork.Stage3BoxQuadSeparation.resistive_ladder_exponential_voltage_decay",
        "TCSNetwork.Stage3BoxQuadSeparation.hybrid_simultaneous_failure_on_tail_ladder",
        "TCSNetwork.Stage3BoxQuadSeparation.boxquad_universal_dominance_over_all_circulations",
        "TCSNetwork.Stage3BoxQuadSeparation.boxquad_huber_pointwise_optimality_and_irls_identity",
    ]),
    ("Stage3_BoxQuad_Convergence_And_QuadraticRounding.lean", [
        "TCSNetwork.Stage3BoxQuadConvergence.boxquad_kkt_quadratic_lower_bound",
        "TCSNetwork.Stage3BoxQuadConvergence.boxquad_nonempty_clamped_witness_and_active_budget",
        "TCSNetwork.Stage3BoxQuadConvergence.boxquad_low_opt_escaping_concentration_and_voltage_wall",
        "TCSNetwork.Stage3BoxQuadConvergence.boxquad_exact_quadratic_cancellation_rounding",
        "TCSNetwork.Stage3BoxQuadConvergence.boxquad_static_polylog_high_signal_rounding_half_opt",
    ]),
    ("Stage3_HodgeTruncated_And_PrimalDual_BoxQuad.lean", [
        "TCSNetwork.Stage3HodgeTruncatedPrimalDual.boxquad_sharp_witness_linf_drop_no_alpha_loss",
        "TCSNetwork.Stage3HodgeTruncatedPrimalDual.ye_primal_dual_norm_floor_three_quarters",
        "TCSNetwork.Stage3HodgeTruncatedPrimalDual.boxquad_contains_l2_ball_dominance",
        "TCSNetwork.Stage3HodgeTruncatedPrimalDual.hodge_soft_threshold_exact_properties",
        "TCSNetwork.Stage3HodgeTruncatedPrimalDual.hodge_truncated_boxquad_upper_and_lap_ratio",
    ]),
    ("Stage3_P0P1P2P3_ConnectedWall_L1Overcharge_And_M13EnergyBoost.lean", [
        "TCSNetwork.Stage3P0P1P2P3.p0_connected_long_light_trap_kills_ht_sherman",
        "TCSNetwork.Stage3P0P1P2P3.p1_l1_toll_overcharges_small_y_spine_vs_boxquad",
        "TCSNetwork.Stage3P0P1P2P3.p2_dual_rayleigh_resistance_doubling_energy_increase",
        "TCSNetwork.Stage3P0P1P2P3.p2_m_one_third_smooth_boost_optimal_balance",
        "TCSNetwork.Stage3P0P1P2P3.p3_polylog_outer_bound_under_bounded_unlocking_depth",
    ]),
    ("Stage3_SerialBottleneck_Refutes_BoxQuad_Polylog.lean", [
        "TCSNetwork.Stage3SerialBottleneckRefutation.serial_chain_premature_wall_slamming",
        "TCSNetwork.Stage3SerialBottleneckRefutation.trust_region_multiplicative_escape_cap",
        "TCSNetwork.Stage3SerialBottleneckRefutation.serial_bottleneck_disjoint_epochs_lower_bound",
        "TCSNetwork.Stage3SerialBottleneckRefutation.tight_refutation_of_polylog_outer_iterations_alpha_and_log",
    ]),
    ("Stage3_RouteAB_AsymResidual_DiodeDomino_And_DynamicHysteresis.lean", [
        "TCSNetwork.Stage3RouteAB.asym_residual_majorizer_log_outer_iterations",
        "TCSNetwork.Stage3RouteAB.long_step_symmetric_boxquad_single_stage_cap",
        "TCSNetwork.Stage3RouteAB.diode_domino_chain_exact_single_flip_per_solve",
        "TCSNetwork.Stage3RouteAB.flat_dynamic_msf_decrease_restore_hysteresis_wall",
    ]),
    ("Stage3_Atomic1_AsymBoxQuad_Equivalence_And_InnerBarriers.lean", [
        "TCSNetwork.Stage3Atomic1.asym_boxquad_single_call_maxflow_equivalence",
        "TCSNetwork.Stage3Atomic1.serial_fake_path_trap_kills_homosherman",
        "TCSNetwork.Stage3Atomic1.huber_diode_dual_one_smooth_and_condition_number_wall",
        "TCSNetwork.Stage3Atomic1.shifted_symmetric_box_backward_leakage_wall",
    ]),
    ("Stage3_Atomic2_DynamicTree_LocalMin_Voronoi_And_SubpolyWall.lean", [
        "TCSNetwork.Stage3Atomic2.stretch_guarded_swap_no_fixed_point_under_max_stretch_wall",
        "TCSNetwork.Stage3Atomic2.star_shift_strict_1swap_local_minimum_omega_sqrt_n",
        "TCSNetwork.Stage3Atomic2.voronoi_mpx_single_edge_toggle_recourse_vs_stretch_wall",
        "TCSNetwork.Stage3Atomic2.recursive_contraction_subpolynomial_barrier",
    ]),
    ("Stage3_Track1_DecrementalWall_And_Track2_ExactSP_AsymBoxQuad.lean", [
        "TCSNetwork.Stage3Track1Track2.monotone_envelope_additive_crawling_wall",
        "TCSNetwork.Stage3Track1Track2.sp_series_parallel_exact_subdifferential_duality",
        "TCSNetwork.Stage3Track1Track2.sp_small_to_large_merge_work_n_log_n",
        "TCSNetwork.Stage3Track1Track2.exact_sp_mincost_flow_m_log2_m_log_mUW",
    ]),
    ("Stage3_BoundedTreewidth_TropicalL1IPM.lean", [
        "TCSNetwork.Stage3BoundedTreewidthTropical.tropical_negative_cycle_iff_min_ratio_below_lambda",
        "TCSNetwork.Stage3BoundedTreewidthTropical.lazy_portal_budget_slack_fidelity",
        "TCSNetwork.Stage3BoundedTreewidthTropical.lazy_portal_total_leaf_triggers_bound",
        "TCSNetwork.Stage3BoundedTreewidthTropical.bounded_treewidth_tropical_l1_ipm_polylog_total_work",
    ]),
    ("Stage3_SingleScale_SPT_BoundedTreewidth_And_PlanarReduction.lean", [
        "TCSNetwork.Stage3SingleScaleSPTTreewidth.single_fixed_scale_alpha_quarter_always_has_neg_cycle",
        "TCSNetwork.Stage3SingleScaleSPTTreewidth.spt_tree_portal_count_reduces_ancestors_to_tau_H",
        "TCSNetwork.Stage3SingleScaleSPTTreewidth.single_scale_spt_treewidth_l1_ipm_tau4_work",
        "TCSNetwork.Stage3SingleScaleSPTTreewidth.planar_exact_neg_cycle_reduces_to_distance_query",
    ]),
    ("Stage3_WeaponsABC_DirectedPrecond_NonTreeBourgain_And_BlockingFlowWalls.lean", [
        "TCSNetwork.Stage3WeaponsABC.weaponA_linear_directed_preconditioner_impossibility_and_dag_scc",
        "TCSNetwork.Stage3WeaponsABC.weaponB_bourgain_embedding_single_edge_toggle_omega_n",
        "TCSNetwork.Stage3WeaponsABC.weaponC_dinic_goldberg_rao_sqrt_m_phase_wall",
        "TCSNetwork.Stage3WeaponsABC.weaponC_relaxed_blocking_flow_braess_interference",
    ]),
    ("Stage3_OMv_And_Monotonicity_Impossibility_For_L1IPM.lean", [
        "TCSNetwork.Stage3OMvMonotonicity.oumv_directed_min_ratio_cycle_infinite_gap_reduction",
        "TCSNetwork.Stage3OMvMonotonicity.oumv_undirected_min_ratio_cycle_three_halves_gap",
        "TCSNetwork.Stage3OMvMonotonicity.incremental_only_skew_symmetry_bypass_wall",
        "TCSNetwork.Stage3OMvMonotonicity.monotone_split_alternating_cycle_blindness",
    ]),
    ("Stage3_TwoTier_GlobalAcc_Treewidth_Tau3_LogN.lean", [
        "TCSNetwork.Stage3TwoTierTreewidth.two_tier_global_acc_exact_slack_fidelity",
        "TCSNetwork.Stage3TwoTierTreewidth.two_tier_heavy_triggers_independent_of_tau_and_H",
        "TCSNetwork.Stage3TwoTierTreewidth.two_tier_light_flushes_bound",
        "TCSNetwork.Stage3TwoTierTreewidth.two_tier_treewidth_tropical_l1_ipm_tau3_logn_work",
    ]),
    ("Stage3_TightAlphaStep_Rank1Tropical_And_APSP_LowerBound.lean", [
        "TCSNetwork.Stage3TightAlphaRank1APSP.exact_alpha_order_step_drop_log2_iters",
        "TCSNetwork.Stage3TightAlphaRank1APSP.rank1_tropical_decrease_exact_tau2_update",
        "TCSNetwork.Stage3TightAlphaRank1APSP.l1_ipm_dual_arc_opposite_monotonicity",
        "TCSNetwork.Stage3TightAlphaRank1APSP.apsp_hardness_of_tropical_bag_merge",
    ]),
    ("Stage3_EndToEnd_Verified_SP_And_Tropical_Executable.lean", [
        "TCSNetwork.Stage3EndToEndExecutable.sp_executable_route_feasible_and_exact",
        "TCSNetwork.Stage3EndToEndExecutable.sp_executable_maxflow_equals_mincut",
        "TCSNetwork.Stage3EndToEndExecutable.exec_floyd_warshall_johnson_soundness",
        "TCSNetwork.Stage3EndToEndExecutable.exec_floyd_warshall_monotone_and_rank1_sound",
    ]),
    ("Stage3_FinalBoss_SubcriticalBeta_And_DumbbellExpander.lean", [
        "TCSNetwork.Stage3FinalBossBeta.subcritical_beta_threshold_for_polylog",
        "TCSNetwork.Stage3FinalBossBeta.boundary_linked_expander_pruning_beta_cancellation",
        "TCSNetwork.Stage3FinalBossBeta.dumbbell_expander_omniscient_1swap_diameter_doubling",
        "TCSNetwork.Stage3FinalBossBeta.hlt_diameter_cap_breaks_monotone_level_potential",
    ]),
    ("Stage3_SPGraft_Acyclicity_And_DoubleBroom_KSwap_Wall.lean", [
        "TCSNetwork.Stage3SPGraftDoubleBroom.spgraft_depth_monotone_reparent_acyclic",
        "TCSNetwork.Stage3SPGraftDoubleBroom.double_broom_pigeonhole_untouched_tails",
        "TCSNetwork.Stage3SPGraftDoubleBroom.double_broom_kswap_diameter_doubling_wall",
        "TCSNetwork.Stage3SPGraftDoubleBroom.double_broom_polylog_conductance_valid_expander",
    ]),
    ("Stage3_MultiTreeEnsemble_CentroidDestruction_And_DP_Wall.lean", [
        "TCSNetwork.Stage3MultiTreeEnsemble.expander_centroid_cut_load_omega_n",
        "TCSNetwork.Stage3MultiTreeEnsemble.multitree_ensemble_adaptive_k_deletion_total_destruction",
        "TCSNetwork.Stage3MultiTreeEnsemble.multitree_lazy_rebuild_zero_amortized_gain",
        "TCSNetwork.Stage3MultiTreeEnsemble.dp_oblivious_reduction_m_three_halves_wall",
    ]),
    ("Stage3_Route1_MWU_DecrementalDAGSSSP_And_PushRelabel.lean", [
        "TCSNetwork.Stage3Route1MWUPushRelabel.mwu_decremental_sssp_positive_shallow_bound",
        "TCSNetwork.Stage3Route1MWUPushRelabel.dag_hop_rounding_multiplicative_and_additive_wall",
        "TCSNetwork.Stage3Route1MWUPushRelabel.dag_topological_binary_rounding_sum_barrier",
        "TCSNetwork.Stage3Route1MWUPushRelabel.push_relabel_deadend_quadratic_relabels_and_height_cap_wall",
    ]),
]
for fname, thms in files:
    src = (dir_p / fname).read_text()
    tail = "\n" + "\n".join(f"#print axioms {t}" for t in thms) + "\n"
    res = subprocess.run(
        ["lake", "env", "lean", "--stdin"],
        input=src + tail,
        text=True,
        capture_output=True,
        check=True,
    )
    print(f"--- {fname} ---")
    print(res.stdout.strip())
PY
