"""Named response architectures from the modeling memo."""
from __future__ import annotations
from dataclasses import replace
from model import SimConfig, SignalLayer


def default(**overrides) -> SimConfig:
    cfg = SimConfig(layers=(SignalLayer(lambda_=0.2, tau=14.0),))
    return replace(cfg, **overrides) if overrides else cfg


def bottom_up(**overrides) -> SimConfig:
    """High peripheral sensitivity, slow + diffuse response (CHW-heavy)."""
    cfg = SimConfig(rho=0.6, layers=(SignalLayer(lambda_=0.4, tau=45.0),))
    return replace(cfg, **overrides) if overrides else cfg


def top_down(**overrides) -> SimConfig:
    """Modest signal, fast + sharp response (rapid-response-team-heavy)."""
    cfg = SimConfig(rho=0.9, layers=(SignalLayer(lambda_=0.15, tau=7.0),))
    return replace(cfg, **overrides) if overrides else cfg


def hybrid(**overrides) -> SimConfig:
    """Fast-low-sensitivity ento sentinel layered on slow-moderate facility layer."""
    cfg = SimConfig(
        rho=0.85,
        layers=(SignalLayer(lambda_=0.05, tau=5.0),
                SignalLayer(lambda_=0.3, tau=30.0)),
    )
    return replace(cfg, **overrides) if overrides else cfg


def single_layer(lambda_: float, tau: float, rho: float, **overrides) -> SimConfig:
    cfg = SimConfig(rho=rho, layers=(SignalLayer(lambda_=lambda_, tau=tau),))
    return replace(cfg, **overrides) if overrides else cfg
