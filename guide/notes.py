"""Reading notes, module scope and navigation for this paper."""
TITLE = "Faster modes and exceptional directions in scalar–Gauss–Bonnet gravity"
BRAND = "Faster modes"
PROJECT = "FasterModes"
INTRO = "When does a black hole admit real wave speeds in every direction?"
NAV = [("horizon","Horizon"),("onset","Dilatonic onset"),("sky","Exceptions")]
ICON = '<circle cx="20" cy="18" r="15"/><path d="M5 18h30M20 3v30M9 29 31 7"/><path stroke="#b7552e" stroke-width="3" d="M5 18a15 15 0 0 1 4-10M35 18a15 15 0 0 1-4 10"/>'
SCOPE = ("The proofs take the field equations, metric bounds, limiting polynomial, relevant horizon jet, "
         "screen signs and cone properties as stated inputs where needed. Global continuation, the geometric "
         "symbol reduction, Gårding’s theorem and the realization of pointwise data as solutions remain in the paper.")
MODULES = {
    "Horizon": ("The sharp horizon threshold", "§6.3", "eq-horizon-Q", "horizon",
        "Factor the horizon polynomial and order both roots. Transfer their sign through the regular horizon equation to the exact coupling threshold."),
    "Directions": ("The obstruction to exceptions", "§6.2", "eq-tilt-bound", "horizon",
        "Derive the tilt bound and the transverse sign directly from the three metric equations and exterior inequalities. The local screen lemmas give the physical implication."),
    "Exterior": ("Real roots in every direction", "§6.4", "eq-Qspace", "horizon",
        "Interpolate the endpoint component bounds, then factor the quartic into four real linear factors with multiplicities. Radial continuation and the endpoint estimates enter separately."),
    "Obstruction": ("Changing the time direction", "§6.5", "eq-radial-poly", "horizon",
        "Given the cone and rotation properties and failure of static time, construct a root-free radial contraction. Gårding’s theorem itself is a paper input."),
    "Critical": ("The first radial correction", "§6.6", "thm-critical", "onset",
        "Differentiate the spatial term from the supplied metric jet. Compute the derivative of a differentiable simple root and prove its one-sided sign and the dilatonic window."),
    "Conic": ("Prescribing up to four directions", "§7", "th-realization", "sky",
        "Construct the two affine factors for any finite set of at most four points on the unit conic. The field-equation construction and exclusion of other directions are in Appendix C.")
}
NOTES = {
 "thm:blackhole": ("Two questions about the same wave", "A faster real root can coexist with a nonreal pair. The first claim is about the existence of one real speed above light. Hyperbolicity requires reality for all the roots in the stated time direction.", "horizon","coupling_threshold","black_holes"),
 "eq:threshold": ("The open exterior matters", "At equality one horizon limit vanishes, but the exterior estimate in §6.4 is strict for every finite radius outside the horizon. The all-radius result uses linear coupling.", "horizon","spatial_negative","exterior_algebra"),
 "thm:stationary": ("Only a local inheritance hypothesis", "A timelike vector must annihilate the scalar at the event. The conclusion forces at least one faster direction for each admissible observer. The spherical theorem is stronger.", "sky","","gradients"),
 "ass:kinetic": ("What the kinetic test controls", "The inertia test fixes the high-speed sign and controls the physical kinetic form. The spatial and mixed terms still have to be tested.", "horizon","","quartic"),
 "lem:sign": ("The sign needed for an exception", "A direction without a faster real root has a restricted transverse tidal sign. In a spherical exterior the metric equations force a violation whenever the pure speed is at most one.", "horizon","exterior_dichotomy","tilt"),
 "prop:exterior": ("The global input", "The radial estimates in Appendix A allow the local characteristic tests to be used at every finite exterior point. Checking the horizon polynomial alone would miss this step.", "horizon","tilt_bound","exterior_algebra"),
 "eq:radial-poly": ("Why a change of time fails", "In the radial timelike sector neither factor vanishes. The cone argument first removes the angular part by rotational averaging, then contracts the radial component to reach static time.", "horizon","no_time_direction","black_holes"),
 "eq:tilt-bound": ("An angular restriction", "A candidate exception must lie near the tangential directions. Substituting this restriction in the transverse curvature formula yields the contradiction.", "horizon","exterior_dichotomy","tilt"),
 "eq:horizon-Q": ("Where the critical number comes from", "The leading coefficient stays negative for c below 2. At c = 3/2 the constant term changes sign. The faster root stays positive throughout, so the slower one crosses zero.", "horizon","horizon_factor","black_holes"),
 "eq:xpm": ("Interpolating in the radial fraction", "The three limiting squared speeds are affine in z. At z = 1 they all approach one. At any finite exterior radius the separate radial argument applies.", "horizon","angular_band","black_holes"),
 "eq:Qspace": ("Why the endpoint estimates suffice", "Twice the squared length of the affine triple is convex. Dropping the nonpositive trace term leaves an upper bound controlled by the tangential and radial estimates.", "horizon","energy_convex","exterior_algebra"),
 "thm:critical": ("What changes for nonlinear coupling", "The first derivative of the coupling fixes the limiting roots. Its second derivative can change their immediate radial behaviour at equality. A global exterior claim needs further control.", "onset","critical_slope","critical_series"),
 "eq:derivative": ("The marginal case", "The first derivative changes sign at μₕ = −23/108. At equality the first-order test is silent. Higher coupling derivatives then matter.", "onset","critical_collar","critical_series"),
 "eq:dilaton-window": ("Converting the coupling convention", "With the factor of one quarter in the exponential action, the ratio here equals 16γₕ². This gives strict lower and upper endpoints for the stated window.", "onset","dilatonic_window","dilaton"),
 "fig:dilaton": ("Mass minimum and first tangential zero", "The minimum on the sampled branch is distinct from onset. The zero tracks one tangential pair and does not determine the entire collar on which no time direction works.", "onset","","dilaton"),
 "fig:horizon": ("Angular horizon limits and the kinetic factor", "The critical zero occurs while the temporal kinetic factor is positive. Only in the excluded limit c → 2 does that factor vanish.", "horizon","slow_sign","black_holes"),
 "th:realization": ("Choosing the zeros", "A line at infinity selects no point, a tangent selects one and a chord selects two. Two factors suffice for any prescribed set of up to four points on the transverse circle.", "sky","prescribe","realization"),
 "fig:conic": ("Five configurations on the transverse conic", "Move the marked points in the guide. The circle construction specifies a quadratic restriction. Appendix C supplies the additional ingredients that realize it physically.", "sky","chord_zeros","realization"),
 "tab:gradient": ("Check the domain of each bound", "A bound on the transverse circle and a bound on the full observer sky are different statements. The scalar gradient and the source determine which one applies.", "sky","","null_gradient"),
 "thm:several": ("Why five points change the classification", "For independent coupling differentials the principal null directions of nonzero Weyl curvature give the finite bound. Five exceptions force zero Weyl curvature. The span then distinguishes a round circle from the whole sky.", "sky","","converse"),
 "thm:several-realization": ("The full-sky construction", "Appendix D constructs configurations for independent couplings with real roots in every direction at the event. These are local examples, independent of the black-hole exterior theorem.", "sky","","realization")
}
