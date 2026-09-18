import numpy as np
import matplotlib.pyplot as plt
import streamlit as st
 
def equilibrium_curve(alpha, x):
    return (alpha * x) / (1 + (alpha - 1) * x)
 
def equilibrium_x_from_y(alpha, y):
    return y / (alpha - (alpha - 1) * y)
 
def rectifying_line(R, xD, x):
    return (R / (R + 1)) * x + xD / (R + 1)
 
def find_intersection(R, xD, q, zF):
    if abs(q - 1) < 1e-6:
        x_int = zF
        y_int = rectifying_line(R, xD, x_int)
    else:
        a1 = R / (R + 1)
        b1 = xD / (R + 1)
        a2 = q / (q - 1)
        b2 = -zF / (q - 1)
        x_int = (b2 - b1) / (a1 - a2)
        y_int = rectifying_line(R, xD, x_int)
    return x_int, y_int
 
def stripping_line(xB, x_int, y_int, x):
    slope = (y_int - xB) / (x_int - xB)
    return slope * (x - xB) + xB
 
def minimum_reflux(alpha, xD, xB, zF, q):
    """
    R_min is set by the pinch point: where the q-line crosses the
    equilibrium curve. That point is only x = zF when q = 1 (vertical
    q-line). For every other q it has to be solved for directly, so we
    intersect the q-line with the equilibrium curve properly instead of
    assuming x_pinch = zF or zF/q.
    """
    if abs(q - 1) < 1e-6:
        # Saturated liquid feed: q-line is vertical at x = zF
        x_pinch = zF
        y_pinch = equilibrium_curve(alpha, x_pinch)
    elif abs(q) < 1e-6:
        # Saturated vapor feed: q-line is horizontal at y = zF
        y_pinch = zF
        x_pinch = equilibrium_x_from_y(alpha, y_pinch)
        y_pinch = equilibrium_curve(alpha, x_pinch)
    else:
        m = q / (q - 1)
        c = -zF / (q - 1)
        # Solve m*x + c = alpha*x / (1 + (alpha-1)*x)  for x:
        # m(alpha-1) x^2 + [m + c(alpha-1) - alpha] x + c = 0
        A = m * (alpha - 1)
        B = m + c * (alpha - 1) - alpha
        C = c
        if abs(A) < 1e-12:
            x_pinch = -C / B
        else:
            disc = max(B**2 - 4 * A * C, 0.0)
            r1 = (-B + disc**0.5) / (2 * A)
            r2 = (-B - disc**0.5) / (2 * A)
            candidates = [r for r in (r1, r2) if 0.0 <= r <= 1.0]
            if candidates:
                x_pinch = min(candidates, key=lambda r: abs(r - zF))
            else:
                x_pinch = zF  # fallback safety net
        y_pinch = equilibrium_curve(alpha, x_pinch)
 
    if abs(y_pinch - x_pinch) < 1e-9:
        return 0.0
    R_min = (xD - y_pinch) / (y_pinch - x_pinch)
    return max(0.0, R_min)
 
def count_stages(alpha, R, xD, xB, q, zF):
    x_int, y_int = find_intersection(R, xD, q, zF)
    stages = []
    n_stages = 0
    feed_stage = None
    x_current = xD
    y_current = xD
    stages.append((x_current, y_current))
 
    for _ in range(100):
        if x_current <= xB:
            break
        x_eq = equilibrium_x_from_y(alpha, y_current)
        x_eq = max(x_eq, 0.0)
        stages.append((x_eq, y_current))
        n_stages += 1
        if x_eq <= xB:
            break
        if x_eq > x_int:
            y_next = rectifying_line(R, xD, x_eq)
        else:
            if feed_stage is None:
                feed_stage = n_stages
            y_next = stripping_line(xB, x_int, y_int, x_eq)
        stages.append((x_eq, y_next))
        x_current = x_eq
        y_current = y_next
 
    if feed_stage is None:
        feed_stage = n_stages
    return stages, n_stages, feed_stage
 
def plot_mccabe_thiele(alpha, R, xD, xB, zF, q):
    fig, ax = plt.subplots(figsize=(8, 8))
    x = np.linspace(0, 1, 500)
    y_eq = equilibrium_curve(alpha, x)
    ax.plot(x, y_eq, 'b-', linewidth=2, label=f'Equilibrium Curve (α={alpha})')
    ax.plot(x, x, 'k--', linewidth=1, label='y = x')
    x_int, y_int = find_intersection(R, xD, q, zF)
    x_rect = np.linspace(xB, xD, 300)
    y_rect = rectifying_line(R, xD, x_rect)
    ax.plot(x_rect, y_rect, 'g-', linewidth=2, label=f'Rectifying Line (R={R})')
    x_strip = np.linspace(xB, x_int, 300)
    y_strip_vals = stripping_line(xB, x_int, y_int, x_strip)
    ax.plot(x_strip, y_strip_vals, 'r-', linewidth=2, label='Stripping Line')
    if abs(q - 1) < 1e-6:
        ax.axvline(x=zF, color='purple', linestyle='--', linewidth=1.5, label='q-line (Saturated Liquid)')
    else:
        x_q = np.linspace(max(0, zF - 0.3), min(1, zF + 0.3), 300)
        y_q = (q / (q - 1)) * x_q - zF / (q - 1)
        mask = (y_q >= 0) & (y_q <= 1)
        ax.plot(x_q[mask], y_q[mask], color='purple', linestyle='--', linewidth=1.5, label=f'q-line (q={q})')
    stages, n_stages, feed_stage = count_stages(alpha, R, xD, xB, q, zF)
    stage_x = [pt[0] for pt in stages]
    stage_y = [pt[1] for pt in stages]
    ax.plot(stage_x, stage_y, color='orange', linewidth=1.5, label=f'Stages (N={n_stages}, Feed={feed_stage})')
    ax.axvline(x=xD, color='green',  linestyle=':', alpha=0.5, linewidth=1)
    ax.axvline(x=xB, color='red',    linestyle=':', alpha=0.5, linewidth=1)
    ax.axvline(x=zF, color='purple', linestyle=':', alpha=0.3, linewidth=1)
    ax.text(xD, -0.04, f'xD={xD}', ha='center', color='green',  fontsize=9)
    ax.text(xB, -0.04, f'xB={xB}', ha='center', color='red',    fontsize=9)
    ax.text(zF, -0.07, f'zF={zF}', ha='center', color='purple',  fontsize=9)
    R_min = minimum_reflux(alpha, xD, xB, zF, q)
    ax.text(0.05, 0.92, f'R_min = {R_min:.3f}\nR / R_min = {R/R_min:.2f}',
            transform=ax.transAxes, fontsize=10,
            bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel('x (Liquid Mole Fraction)', fontsize=12)
    ax.set_ylabel('y (Vapor Mole Fraction)', fontsize=12)
    ax.set_title('McCabe-Thiele Diagram', fontsize=14, fontweight='bold')
    ax.legend(loc='upper left', fontsize=9)
    ax.grid(True, alpha=0.3)
    return fig, n_stages, feed_stage
 
st.set_page_config(page_title="McCabe-Thiele Solver", page_icon="🧪", layout="wide")
st.title("🧪 McCabe-Thiele Distillation Solver")
st.markdown("**Binary distillation design tool** — built for Chemical Engineers")
st.markdown("---")
 
st.sidebar.header("📥 Input Parameters")
st.sidebar.subheader("Feed & Products")
zF = st.sidebar.slider("Feed Composition zF",      0.01, 0.99, 0.45, 0.01)
xD = st.sidebar.slider("Distillate Composition xD", 0.50, 0.99, 0.95, 0.01)
xB = st.sidebar.slider("Bottoms Composition xB",   0.01, 0.49, 0.05, 0.01)
st.sidebar.subheader("Column Parameters")
alpha = st.sidebar.slider("Relative Volatility α", 1.1, 6.0,  2.5, 0.1)
R     = st.sidebar.slider("Reflux Ratio R",        0.1, 10.0, 1.5, 0.1)
st.sidebar.subheader("Feed Condition")
q_label = st.sidebar.selectbox("Feed Thermal Condition (q)", options=[
    "Saturated Liquid (q = 1.0)",
    "Saturated Vapor (q = 0.0)",
    "Subcooled Liquid (q = 1.2)",
    "Partial Vapor (q = 0.5)",
    "Superheated Vapor (q = -0.2)"
])
q_map = {
    "Saturated Liquid (q = 1.0)":   1.0,
    "Saturated Vapor (q = 0.0)":    0.0,
    "Subcooled Liquid (q = 1.2)":   1.2,
    "Partial Vapor (q = 0.5)":      0.5,
    "Superheated Vapor (q = -0.2)": -0.2
}
q = q_map[q_label]
st.sidebar.markdown("---")
st.sidebar.markdown("Built by **Bhoomi Khare** | ChemE, BIT Mesra")
 
error = False
if xB >= zF:
    st.error("⚠️ xB must be less than zF")
    error = True
if zF >= xD:
    st.error("⚠️ zF must be less than xD")
    error = True
R_min = minimum_reflux(alpha, xD, xB, zF, q)
if R <= R_min:
    st.error(f"⚠️ R ({R}) must be greater than R_min ({R_min:.3f}). Please increase R.")
    error = True
 
if not error:
    fig, n_stages, feed_stage = plot_mccabe_thiele(alpha, R, xD, xB, zF, q)
    col1, col2 = st.columns([2, 1])
    with col1:
        st.subheader("📊 McCabe-Thiele Diagram")
        st.pyplot(fig)
    with col2:
        st.subheader("📋 Results Summary")
        st.metric("Theoretical Stages", n_stages)
        st.metric("Feed Stage",         feed_stage)
        st.metric("R_min",              f"{R_min:.3f}")
        st.metric("R / R_min",          f"{R/R_min:.2f}")
        st.markdown("---")
        st.subheader("🔢 Input Summary")
        import pandas as pd
        data = {
            "Parameter":   ["zF", "xD", "xB", "α", "R", "q"],
            "Value":       [zF, xD, xB, alpha, R, q],
            "Description": ["Feed composition", "Distillate composition",
                            "Bottoms composition", "Relative volatility",
                            "Reflux ratio", "Feed condition"]
        }
        st.dataframe(data, hide_index=True, use_container_width=True)
        st.markdown("---")
        st.subheader("📖 Feed Condition Guide")
        st.markdown("""
| q value | Condition |
|---------|-----------|
| q > 1   | Subcooled liquid |
| q = 1   | Saturated liquid |
| 0 < q < 1 | Partial vapor |
| q = 0   | Saturated vapor |
| q < 0   | Superheated vapor |
        """)
 
