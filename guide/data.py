"""Reproduce the numerical illustration from the actual radial solver."""
from checks.dilaton import grid, solve, turning

def data():
    pmin, minimum = turning(2)
    rows = []
    for p in sorted(set(grid()+[pmin,1/3]), reverse=True):
        row = solve(1, p, 2)
        if p == 1/3:
            onset = len(rows)
        if p == pmin:
            turn = len(rows)
        rows.append([round(v,10) for v in (p,2/(1+p),row.g,row.mass)] +
                    [round(row.edge,10) if p < 1/3 else None])
    if not (onset < turn and rows[turn][3] == min(r[3] for r in rows)
            and abs(rows[onset][3]-1.203599)<1e-6 and abs(minimum.mass-1.202664)<1e-6
            and abs(rows[-1][-1]-1.006753)<1e-6):
        raise ValueError("Onset, turning point or first zero changed")
    return dict(columns=["p","c","gamma","mass","r0_over_rh"],branch=rows,
                critical=onset,turn=turn)
