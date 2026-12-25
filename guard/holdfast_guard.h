/* holdfast_guard: admission guard for grid-forming controller settings.
 *
 * A supervisory layer (fixed rules or a learned policy) proposes inertia H and damping D for the grid strength it
 * measures. The guard admits the proposal only if the certified ride-through time for the whole grid cell around it
 * covers the required ride-through time; otherwise the caller keeps its fallback setting.
 *
 * No heap, no recursion, no floating-point division in the hot path beyond a few compares; table from
 * verify/envelope.py (holdfast_envelope_autogen.h).
 */
#ifndef HOLDFAST_GUARD_H
#define HOLDFAST_GUARD_H

typedef struct {
    float scr_est;      /* estimated short-circuit ratio at the terminals */
    float scr_rel_err;  /* relative uncertainty of that estimate, e.g. 0.2 for +-20% */
    float H;            /* proposed inertia constant [s] */
    float D;            /* proposed damping [pu] */
} hf_proposal;

typedef struct {
    int   admitted;     /* 1 = inside the certified envelope */
    float cct_lb;       /* certified ride-through lower bound used for the decision [s] (0 if outside the table) */
    int   proved;       /* 1 = cct_lb is proved for this exact (SCR, H, D): SCR on a grid value, (H, D) anywhere in the
                           table (grid point or inside a proved cell). 0 = SCR fell between grid values and was snapped
                           down to the next grid value, which is not covered by a proof (CCT is not monotone in SCR). */
} hf_decision;

/* t_req: ride-through time the setting must be certified for [s]. */
hf_decision hf_guard_admit(const hf_proposal *p, float t_req);

#endif
