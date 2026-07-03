"""
mtorc1_optimize.py — Fase 2: capa de optimización sobre el ODE bicompartimental.

Busca el protocolo que maximiza el Índice de Selectividad Anabólica (ISA)
sujeto a preservación de masa muscular (Q_final >= Q_min), manteniendo FIJO
el presupuesto total de leucina (comparación isonitrogenada): el optimizador
solo modula timing, colocación del ejercicio, contexto glucídico y
fraccionamiento — no la carga total de nutriente.

Variables de decisión (6):
    0 pulse_offset   desfase del pulso principal respecto al ejercicio (h)  [-6, 12]
    1 n_pulses       nº de pulsos de leucina por día                        [1, 4]  (redondeado)
    2 exercise_hour  hora del día de la sesión de fuerza                    [4, 20]
    3 carb_frac      fracción de carbohidrato entregada [0=restr. total,1=pleno] [0, 1]
    4 ins_bolus      amplitud del bolo de insulina exógena                  [0, 0.8]
    5 pulse_width    anchura del pulso (h) — fraccionamiento                [0.3, 1.5]
"""
from __future__ import annotations
import numpy as np
from scipy.optimize import differential_evolution
from mtorc1_model import Params, Protocol, simulate, selectivity_index

# Presupuesto fijo de leucina (unidades·h sobre 7 días) — el mismo de la Fase 1
TARGET_LEU = 1.8 * 14 * 0.5   # = 12.6
HORIZON = 168.0
Q_MIN = 1.0                    # restricción de preservación de masa

BOUNDS = [(-6, 12), (1, 4), (4, 20), (0.0, 1.0), (0.0, 0.8), (0.3, 1.5)]
VAR_NAMES = ["pulse_offset_h", "n_pulses_day", "exercise_hour",
             "carb_frac", "ins_bolus", "pulse_width_h"]


def build_protocol(x, p: Params, horizon=HORIZON):
    """Traduce un vector de decisión x en un Protocol con presupuesto de leucina fijo."""
    offset, n_pulses, ex_hour, carb_frac, ins_bolus, pw = x
    n_pulses = int(round(np.clip(n_pulses, 1, 4)))
    pw = float(np.clip(pw, 0.3, 1.5))
    ndays = int(horizon // 24)

    # Sesión de fuerza 1/día a ex_hour; pulso principal a ex_hour+offset; resto de pulsos repartidos
    ex_times = [ex_hour + 24 * d for d in range(ndays)]
    meal_times = []
    for d in range(ndays):
        base = ex_hour + offset + 24 * d
        meal_times.append(base)
        for k in range(1, n_pulses):
            meal_times.append((base + k * (12.0 / n_pulses)) % 24 + 24 * d)
    meal_times = [t for t in meal_times if 0 <= t <= horizon]

    n_total = max(len(meal_times), 1)
    leu_dose = TARGET_LEU / (n_total * pw)          # presupuesto fijo
    glc_dose = leu_dose * 0.5 * carb_frac           # carbohidrato escalado por carb_frac

    return Protocol(name="opt", meal_times=meal_times, leu_dose=leu_dose,
                    glc_dose=glc_dose, ins_bolus=float(ins_bolus), pulse_width=pw,
                    exercise_times=ex_times, carb_restricted=False, horizon=horizon)


def objective(x, p: Params, q_min=Q_MIN, penalty=5.0):
    """Minimiza −ISA con penalización suave si la masa cae por debajo de q_min."""
    try:
        proto = build_protocol(x, p)
        sim = simulate(p, proto)
        if not sim["success"]:
            return 1e3
        isa = selectivity_index(sim)
        q_end = sim["Q"][-1]
        pen = penalty * max(0.0, q_min - q_end) ** 2      # cuadrática, activa si Q<q_min
        return -(isa) + pen
    except Exception:
        return 1e3


def optimize(p: Params = None, q_min=Q_MIN, seed=0, maxiter=40, popsize=15, workers=1):
    if p is None:
        p = Params()
    result = differential_evolution(
        objective, BOUNDS, args=(p, q_min), seed=seed, maxiter=maxiter,
        popsize=popsize, tol=1e-4, mutation=(0.5, 1.0), recombination=0.7,
        polish=True, workers=workers, updating="deferred")
    return result


def describe(x, p: Params = None):
    if p is None:
        p = Params()
    proto = build_protocol(x, p)
    sim = simulate(p, proto)
    from mtorc1_model import auc
    return {
        "vars": dict(zip(VAR_NAMES, [round(float(v), 3) for v in x])),
        "ISA": round(selectivity_index(sim), 4),
        "mass_end": round(float(sim["Q"][-1]), 4),
        "MPS_AUC": round(auc(sim, "S"), 3),
        "tumor_mTORC1_AUC": round(auc(sim, "T"), 3),
        "glycolysis_AUC": round(auc(sim, "G"), 3),
        "n_pulses_total": len(proto.meal_times),
    }
