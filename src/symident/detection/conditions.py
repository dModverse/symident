"""Conditions, events and initial values as per-segment inputs of the tape compiler."""

import math
import numbers
import re
from fractions import Fraction

from ..errors import InputError
from ..rexpr import (
    as_number,
    eval_numeric,
    exact_text,
    fraction_text,
    get_symbols,
    is_number,
    replace_symbols,
    sym_sort,
)
from ..sym.charts import log_param_backsub


def num_str(x):
    """A number as text with 15 significant digits, a Fraction exact; TRUE, FALSE, NA and Inf as in R."""
    if isinstance(x, str):
        return x
    if isinstance(x, bool):
        return "TRUE" if x else "FALSE"
    if isinstance(x, int):
        return str(x)
    if isinstance(x, Fraction):
        return fraction_text(x)
    x = float(x)
    if math.isnan(x):
        return "NA"
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    s = f"{x:.15g}"
    if "e" in s:
        mant, ex = s.split("e")
        sign = ex[0]
        digits = ex[1:].lstrip("0")
        s = f"{mant}e{sign}{digits.zfill(2)}"
    return s


class Grid:
    """Condition table: row names and columns of numbers or strings."""

    def __init__(self, rows, cols):
        self.rows = [str(r) for r in rows]
        self.cols = {str(k): list(v) for k, v in cols.items()}
        bad = [k for k, v in self.cols.items() if len(v) != len(self.rows)]
        if bad:
            raise InputError(
                f"conditions: the column {bad[0]} has {len(self.cols[bad[0]])} entries for {len(self.rows)} rows"
            )

    @classmethod
    def from_any(cls, x):
        """A Grid from a pandas DataFrame or a dict with `rows` and `cols`; None and a Grid are returned unchanged."""
        if x is None or isinstance(x, Grid):
            return x
        if hasattr(x, "to_dict") and hasattr(x, "index"):
            return cls(list(x.index), {c: list(x[c]) for c in x.columns})
        if isinstance(x, dict) and "rows" in x:
            return cls(x["rows"], x.get("cols", {}))
        raise TypeError("conditions: a pandas DataFrame or {'rows': [...], 'cols': {...}}")

    @property
    def nrow(self):
        """The number of rows."""
        return len(self.rows)

    def colnames(self):
        """The column names."""
        return list(self.cols)

    def cell(self, i, col):
        """Entry `i` of column `col` as a string."""
        return num_str(self.cols[col][i])

    def is_numeric(self, col):
        """Whether every entry of column `col` is a number."""
        return all(isinstance(v, numbers.Real) and not isinstance(v, bool) for v in self.cols[col])

    def is_character(self, col):
        """Whether column `col` holds a string."""
        return any(isinstance(v, str) for v in self.cols[col])

    def rename(self, frm, to):
        """Rename the columns `frm` to `to` in place."""
        self.cols = {(to[frm.index(k)] if k in frm else k): v for k, v in self.cols.items()}


def as_events(events):
    """Events as dicts of string var, time, value, method, optional root and optional 0-based conditions `cond`."""
    if not events:
        return []
    out = []
    for e in events:
        d = {
            "var": str(e["var"]),
            "time": num_str(e.get("time", "NA")),
            "value": num_str(e["value"]),
            "method": str(e.get("method", "replace")),
            "root": e.get("root"),
        }
        if e.get("cond") is not None:
            d["cond"] = [int(c) for c in e["cond"]]
        out.append(d)
    return out


def compose_event(cur, method, value):
    """The value after an event applies `value` to `cur` by `method` (replace, add or multiply)."""
    if method == "replace":
        return value
    if method == "add":
        return f"({cur}) + ({value})"
    if method == "multiply":
        return f"({cur}) * ({value})"
    raise ValueError(f"unsupported event method '{method}'")


def _resolver(conditions, cond_subs):
    """resolve(val, ci): a value with the grid cell and the per-condition trafo of condition `ci` applied."""
    cols = set(conditions.colnames()) if conditions is not None else set()

    def resolve(val, ci):
        val = str(val).strip()
        v = conditions.cell(ci, val) if val in cols else val
        if cond_subs and ci < len(cond_subs) and cond_subs[ci]:
            sub = cond_subs[ci]
            v = replace_symbols(list(sub), list(sub.values()), v)
        return v

    return resolve


def time_value(t):
    """The numerical value of a resolved event time, None if it contains a symbol."""
    n = as_number(t)
    if n is None and not get_symbols([t]):
        n = eval_numeric(t)
    return n


def start_time(events, conditions=None, cond_subs=None, n=1):
    """The start of the experiment: the earliest event time that resolves to a number in a condition, but at most 0."""
    resolve = _resolver(conditions, cond_subs)
    K = max(1, n, len(cond_subs or []), 0 if conditions is None else conditions.nrow)
    nums = []
    for k in range(K):
        for e in events or []:
            if e.get("root") is None and (e.get("cond") is None or k in e["cond"]):
                nums.append(time_value(resolve(e["time"], k)))
    return min([t for t in nums if t is not None] + [0])


def at_time(value, t):
    """`value` with the clock `time` evaluated at the time `t`."""
    return replace_symbols(["time"], [exact_text(t)], value) if "time" in get_symbols([str(value)]) else value


def resolve_conditions(
    conditions,
    events,
    initial,
    symbols,
    states,
    const_states=(),
    forcings=(),
    equilibrate=False,
    cond_subs=None,
    cond_initial=None,
    n_cond_obs=0,
    renamed=(),
):
    """Per-segment substitutions, initial values and events per condition; `renamed` columns substitute the state."""
    n_grid = 0 if conditions is None else conditions.nrow
    Kcond = max(1, len(cond_subs or []), len(cond_initial or []), n_grid, n_cond_obs)
    if n_grid and cond_subs and len(cond_subs) != n_grid:
        raise ValueError(
            f"the per-condition `trafo` list length ({len(cond_subs)}) must match the condition grid rows ({n_grid})."
        )
    if conditions is None:
        conditions = Grid([str(i + 1) for i in range(Kcond)], {})
    conds = conditions.rows or [str(i + 1) for i in range(max(1, conditions.nrow))]
    cols = conditions.colnames()
    symset = set(symbols)
    sub_cols = [c for c in cols if c in symset]
    const_states = list(const_states)
    dyn_states = [s for s in states if s not in set(const_states)]
    ic_cols = [c for c in sub_cols if c in set(dyn_states) and c not in set(renamed)]
    sub_cols = [c for c in sub_cols if c not in set(ic_cols)]
    ev_all = events or []
    resolve = _resolver(conditions, cond_subs)
    t0 = float(start_time(ev_all, conditions, cond_subs, len(conds)))

    def layout(ev, tstr):
        tnum = [time_value(t) for t in tstr]
        is_t0 = [t is not None and t <= t0 for t in tnum]
        key = [tstr[i] if tnum[i] is None else num_str(tnum[i]) for i in range(len(ev))]
        if all(t is not None for t in tnum):
            post_keys = [num_str(x) for x in sorted({tnum[i] for i in range(len(ev)) if not is_t0[i]})]
        else:
            post_keys = list(dict.fromkeys(key[i] for i in range(len(ev)) if not is_t0[i]))
            kn = [as_number(k) for k in post_keys]
            kn = [k for k in kn if k is not None]
            if any(kn[i] >= kn[i + 1] for i in range(len(kn) - 1)):
                raise ValueError(
                    "with an event time given in parameters, the "
                    "list of events sets the order of the events and must list the numeric "
                    "times ascending."
                )
        seg_of = [1 if is_t0[i] else 2 + post_keys.index(key[i]) for i in range(len(ev))]
        return is_t0, seg_of, [num_str(t0)] + post_keys

    def cell(ci, col):
        return conditions.cell(ci, col)

    dummy_ic0 = {s: "0" for s in dyn_states}
    subs_list, ic0_list, ev0_list, seg_ev_list, time_list, rest_list = [], [], [], [], [], []
    equil_list, chain_of, pos_in_chain = [], [], []
    initial = dict(initial) if initial else None
    n_gaps = 0
    start = num_str(t0)
    for k in range(len(conds)):
        ev = [e for e in ev_all if e.get("cond") is None or k in e["cond"]]
        ev_time = [resolve(e["time"], k) for e in ev]
        is_t0, seg_of, seg_times = layout(ev, ev_time)

        def value(i, k=k, ev=ev, ev_time=ev_time):
            # an event value reads the clock at the event time
            return at_time(resolve(ev[i]["value"], k), ev_time[i])

        n_seg = len(seg_times)
        n_gaps = max(n_gaps, n_seg - 1)
        ev_var = [e["var"] for e in ev]
        ev_method = [e["method"] for e in ev]
        is_switch = [v in set(const_states) for v in ev_var]
        subs_base = {col: cell(k, col) for col in sub_cols}
        if cond_subs and k < len(cond_subs) and cond_subs[k] is not None:
            for nm, v in cond_subs[k].items():
                subs_base[nm] = v
        init_k = cond_initial[k] if cond_initial else initial
        rest = {}
        seg_ev = []
        for j in range(1, n_seg + 1):
            subs = dict(subs_base)
            for cs in const_states:
                si = [i for i in range(len(ev)) if is_switch[i] and ev_var[i] == cs and seg_of[i] <= j]
                if cs in forcings:
                    base = "0"
                elif init_k is not None and cs in init_k:
                    base = at_time(init_k[cs], start)
                else:
                    base = subs_base.get(cs, cs)
                if not si:
                    if base != cs:
                        subs[cs] = base
                    continue
                cur = base
                si.sort(key=lambda i: (seg_of[i], i))
                if j == 1 and cs not in forcings:
                    # an equilibrated condition rests at the value before the events at the start, which apply on top
                    ri = [i for i in si if ev_method[i] == "replace"]
                    rest[cs] = value(ri[-1]) if ri and not equilibrate else cur
                for i in si:
                    cur = compose_event(cur, ev_method[i], value(i))
                subs[cs] = cur
            if j == 1:
                le_idx = [i for i in range(len(ev)) if not is_switch[i] and is_t0[i]]
                ev0 = [{"var": ev_var[i], "method": ev_method[i], "value": value(i)} for i in le_idx]
                ic0, pre = {}, {}
                for X in dyn_states:
                    if X in forcings:
                        pre[X] = "0"
                    elif init_k is not None and X in init_k:
                        pre[X] = str(init_k[X])
                    elif X in ic_cols:
                        pre[X] = resolve(cell(k, X), k)
                    else:
                        pre[X] = X
                    if X != "time":
                        # an initial value reads the clock at the start
                        pre[X] = at_time(pre[X], start)
                # event values at t0 see the states before the events
                at_pre = [x for x in pre if pre[x] != x]

                def before(v):
                    return replace_symbols(at_pre, [f"({pre[x]})" for x in at_pre], v) if at_pre else v

                for X in dyn_states:
                    ops = [i for i in le_idx if ev_var[i] == X]
                    if pre[X] == X and not ops and X not in forcings:
                        continue
                    cur = pre[X]
                    for i in ops:
                        cur = compose_event(cur, ev_method[i], before(value(i)))
                    ic0[X] = cur
            else:
                ev0 = []
                ic0 = dummy_ic0
                seg_ev = [
                    {"var": ev_var[i], "method": ev_method[i], "value": value(i)}
                    for i in range(len(ev))
                    if not is_switch[i] and seg_of[i] == j
                ]
            subs_list.append(subs)
            rest_list.append(rest)
            ic0_list.append(ic0)
            ev0_list.append(ev0)
            seg_ev_list.append([] if j == 1 else seg_ev)
            time_list.append(seg_times[j - 1])
            equil_list.append(bool(equilibrate))
            chain_of.append(k + 1)
            pos_in_chain.append(j)
    return {
        "subs": subs_list,
        "rest_subs": rest_list,
        "ic0": ic0_list,
        "seg_equil": equil_list,
        "events0": ev0_list,
        "seg_events": seg_ev_list,
        "chain_of": chain_of,
        "pos_in_chain": pos_in_chain,
        "conditions": conds,
        "n_conditions": len(conds),
        "n_gaps": n_gaps,
        "times": time_list,
    }


def scaling_component(w, var):
    """The generator component `w*var` of a scaling with weight `w`."""
    w = str(w)
    if w == "1":
        return var
    if w == "-1":
        return f"-{var}"
    if re.fullmatch(r"-?[0-9]+(/[0-9]+)?", w):
        return f"{w}*{var}"
    return f"({w})*{var}"


def log_param_back(res, lp):
    """The result for a log parameter analyzed in X = base^theta, expressed in theta."""
    if res is None or not lp or not isinstance(res, dict) or res.get("rerun_blocks"):
        return res
    X = [str(e["X"]) for e in lp]
    th = [str(e["theta"]) for e in lp]
    b = [str(e["base"]) for e in lp]

    def ren(v):
        return [th[X.index(x)] if x in X else x for x in v]

    res = dict(res)
    res["coordinates"] = ren(res.get("coordinates") or [])
    out = []
    for d in res.get("non_identifiable", []):
        d = dict(d)
        d["support"] = sym_sort(ren(d.get("support", [])))
        vec = d.get("vector")
        if vec is None:
            out.append(d)
            continue
        if d.get("type") == "scaling":
            if not any(k in X for k in vec):
                out.append(d)
                continue
            vec = {k: scaling_component(v, k) for k, v in vec.items()}
            d["type"] = "general"
        d["vector"] = {ren([k])[0]: str(log_param_backsub(str(v), k, X, th, b)) for k, v in vec.items()}
        out.append(d)
    res["non_identifiable"] = out
    return res


def grid_pinned_states(conditions, states):
    """The states among `states` with a numeric column in `conditions`."""
    if conditions is None or not states:
        return []
    out = []
    for c in conditions.colnames():
        if c in states:
            vals = conditions.cols[c]
            if vals and all(is_number(v) for v in vals):
                out.append(c)
    return out


def event_pinned_states(events, conditions):
    """The states set by a replace or add event with a number as value; a value that names a column of the grid must be
    a number in every condition."""
    if not events:
        return []
    cols = conditions.colnames() if conditions is not None else []

    def is_known(v):
        vals = [num_str(x) for x in conditions.cols[v]] if v in cols else [v]
        return bool(vals) and all(is_number(x) for x in vals)

    pinned = []
    for e in events:
        if e["method"] in ("replace", "add") and is_known(e["value"]):
            if e["var"] not in pinned:
                pinned.append(e["var"])
    return pinned


def initial_value_split(trafos, states, taken=()):
    """Rename the state names on the right-hand side of a trafo to fresh initial-value coordinates."""
    trafos = [dict(t) for t in trafos]
    none = {"trafos": trafos, "from": [], "to": []}
    if not trafos or not states:
        return none
    stset = set(states)
    conflict = set()
    for tr in trafos:
        sub_e = [k for k in tr if k not in stset]
        conflict |= set(get_symbols([tr[k] for k in sub_e])) & stset
    # the clock is no initial value
    conflict = [s for s in states if s in conflict and s != "time"]
    if not conflict:
        return none
    taken = list(
        dict.fromkeys(
            list(taken)
            + list(states)
            + [k for tr in trafos for k in tr]
            + [s for tr in trafos for s in get_symbols(list(tr.values()))]
        )
    )
    to = []
    for X in conflict:
        cand = f"{X}_init"
        while cand in taken:
            cand += "0"
        taken.append(cand)
        to.append(cand)
    out = []
    for tr in trafos:
        tr = {k: replace_symbols(conflict, to, v) for k, v in tr.items()}
        for X, t in zip(conflict, to):
            if X not in tr:
                tr[X] = t
        out.append(tr)
    return {"trafos": out, "from": conflict, "to": to}


def rename_result(raw, frm, to):
    """Map the initial-value coordinates back to the names given by the user."""
    if not frm or raw is None or not isinstance(raw, dict):
        return raw

    def ren(x):
        if isinstance(x, str):
            return replace_symbols(to, frm, x)
        return [replace_symbols(to, frm, str(v)) for v in x]

    def ren_names(v):
        return {(frm[to.index(k)] if k in to else k): val for k, val in v.items()}

    def fix_dir(d):
        d = dict(d)
        for fld in ("vector", "infinitesimals"):
            if d.get(fld) is not None:
                d[fld] = {k: (ren(v) if isinstance(v, str) else v) for k, v in ren_names(d[fld]).items()}
        if d.get("support") is not None:
            d["support"] = ren(d["support"])
        return d

    raw = dict(raw)
    if raw.get("coordinates") is not None:
        raw["coordinates"] = ren(raw["coordinates"])
    if isinstance(raw.get("kernel"), dict) and raw["kernel"].get("coords") is not None:
        raw["kernel"] = dict(
            raw["kernel"], coords=[frm[to.index(z)] if z in to else z for z in raw["kernel"]["coords"]]
        )
    if raw.get("non_identifiable") is not None:
        raw["non_identifiable"] = [fix_dir(d) for d in raw["non_identifiable"]]
    return raw
