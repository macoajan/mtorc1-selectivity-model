"""
mtorc1_boolean.py — Fase 4: modelo lógico (booleano) de la red mTORC1.

Desagrega el proxy escalar del ODE (un mTORC1 por compartimento) en la red de
señalización canónica, para probar si la conclusión CUALITATIVA de selectividad
—piso tumoral sostenido + músculo tipo compuerta— sobrevive a (a) la
desagregación mecanística y (b) perturbaciones de la forma funcional de las
reglas (robustez estructural).

Nodos internos (booleanos 0/1):
    AMPK   sensor de estrés energético (ayuno)
    AKT    eje PI3K/AKT (insulina; y KRAS oncogénico en tumor)
    ERK    MAPK (KRAS constitutivo en tumor; mecánico/GF en músculo)
    RSK    efector de ERK sobre TSC/raptor
    TSC    complejo TSC1/2 (inhibe Rheb); activado por AMPK, inhibido por AKT/RSK
    RHEB   Rheb-GTP (ON cuando TSC OFF)
    RAG    Rag GTPasa / sensado de aminoácidos (leucina vía GATOR/Sestrin;
           o macropinocitosis en tumor  <-- ESTE es el 'desacople d' desagregado)
    MTORC1 coincidencia Rheb AND Rag  <-- la compuerta AND canónica desagregada
    PS     síntesis proteica (salida)

Entradas (clamp por condición): LEU, INS, MECH, ENERGY
Rasgos de compartimento: KRAS (1 tumor G13D), MACROP (macropinocitosis, 1 tumor)
"""
from __future__ import annotations
import numpy as np

NODES = ["AMPK","AKT","ERK","RSK","TSC","RHEB","RAG","MTORC1","PS"]

# Condiciones estándar (LEU, INS, MECH, ENERGY)
CONDITIONS = {
    "Ayuno":            dict(LEU=0, INS=0, MECH=0, ENERGY=0),
    "Comida (pulso)":   dict(LEU=1, INS=1, MECH=0, ENERGY=1),
    "Pulso + ejercicio":dict(LEU=1, INS=1, MECH=1, ENERGY=1),
    "Ejercicio ayunas": dict(LEU=0, INS=0, MECH=1, ENERGY=0),
}
COMPARTMENTS = {
    "Musculo": dict(KRAS=0, MACROP=0),
    "Tumor G13D": dict(KRAS=1, MACROP=1),
}


def default_rules():
    """Reglas lógicas por defecto. Cada regla: state,inp,comp -> 0/1."""
    return {
        "AMPK": lambda s,i,c: int(not i["ENERGY"]),
        "AKT":  lambda s,i,c: int(bool(i["INS"]) or bool(c["KRAS"])),
        "ERK":  lambda s,i,c: int(bool(c["KRAS"]) or bool(i["MECH"])),
        "RSK":  lambda s,i,c: int(bool(s["ERK"])),
        # TSC activo (inhibidor ON) si estrés energético Y sin señal de crecimiento que lo releve
        "TSC":  lambda s,i,c: int(bool(s["AMPK"]) and not (bool(s["AKT"]) or bool(s["RSK"]))),
        "RHEB": lambda s,i,c: int(not bool(s["TSC"])),
        # Rag ON por leucina sistémica O por macropinocitosis (independiente de leucina) -> desacople
        "RAG":  lambda s,i,c: int(bool(i["LEU"]) or bool(c["MACROP"])),
        # Coincidencia canónica: ambos requeridos
        "MTORC1": lambda s,i,c: int(bool(s["RHEB"]) and bool(s["RAG"])),
        "PS":   lambda s,i,c: int(bool(s["MTORC1"])),
    }


def relax(inputs, comp, rules=None, max_iter=50):
    """Actualiza sincrónicamente hasta atractor (punto fijo o ciclo corto).
    Devuelve la actividad media de cada nodo sobre el atractor."""
    if rules is None:
        rules = default_rules()
    s = {n: 0 for n in NODES}
    history = []
    for _ in range(max_iter):
        key = tuple(s[n] for n in NODES)
        if key in history:
            # ciclo detectado -> promediar sobre el ciclo
            idx = history.index(key)
            cyc = history[idx:]
            arr = np.array(cyc)
            return dict(zip(NODES, arr.mean(axis=0)))
        history.append(key)
        s = {n: rules[n](s, inputs, comp) for n in NODES}
    return dict(s)


def phenotype(rules=None):
    """Evalúa el fenotipo de selectividad sobre las condiciones canónicas.
    Devuelve dict compartimento->condicion->MTORC1."""
    out = {}
    for cname, comp in COMPARTMENTS.items():
        out[cname] = {}
        for condn, inp in CONDITIONS.items():
            out[cname][condn] = relax(inp, comp, rules)["MTORC1"]
    return out


def selectivity_phenotype(rules=None):
    """El fenotipo cualitativo clave, como test booleano:
        1. piso tumoral: Tumor MTORC1 ON en Ayuno
        2. compuerta muscular OFF: Musculo MTORC1 OFF en Ayuno
        3. compuerta muscular ON:  Musculo MTORC1 ON con Comida
    Devuelve (bool_todo, dict_componentes)."""
    ph = phenotype(rules)
    c1 = ph["Tumor G13D"]["Ayuno"] >= 0.5
    c2 = ph["Musculo"]["Ayuno"] < 0.5
    c3 = ph["Musculo"]["Comida (pulso)"] >= 0.5
    comps = {"piso_tumoral": c1, "musculo_off_ayuno": c2, "musculo_on_comida": c3}
    return (c1 and c2 and c3), comps
