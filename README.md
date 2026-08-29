# 🧪 McCabe-Thiele Distillation Solver

A binary distillation design tool built for Chemical Engineers — enter your column
specs and instantly get the McCabe-Thiele diagram, theoretical stage count, feed
stage location, and minimum reflux ratio.

**🔗 Live app:** https://mccabe-thiele-solver-6icgdpeyndg63tylxie8rd.streamlit.app/

---

## What it does

Given a binary mixture's relative volatility and your desired feed, distillate,
and bottoms compositions, the app:

- Draws the equilibrium curve, rectifying line, stripping line, and q-line
- Graphically steps off theoretical stages between the equilibrium curve and
  operating lines
- Reports the number of theoretical stages, the feed stage location, minimum
  reflux ratio (R_min), and R/R_min
- Supports all five standard feed thermal conditions: subcooled liquid,
  saturated liquid, partial vapor, saturated vapor, and superheated vapor

## How it works

The solver uses the constant relative volatility assumption for the equilibrium
relationship:

```
y = αx / (1 + (α - 1)x)
```

Operating lines follow the standard McCabe-Thiele construction — a rectifying
line from the reflux ratio, a stripping line through (xB, xB), and a q-line
whose slope depends on the feed's thermal condition. Stages are stepped off
algebraically (horizontal to the equilibrium curve, vertical to the operating
line, repeated) rather than by hand-drawing.

The minimum reflux ratio is found by solving for the pinch point — the exact
intersection of the q-line and the equilibrium curve — using a closed-form
quadratic solution, verified against independently published worked examples.

## Running it locally

```bash
git clone https://github.com/yashvardhanraj-star/mccabe-thiele-solver.git
cd mccabe-thiele-solver
pip install -r requirements.txt
streamlit run app.py
```

## Tech stack

- **Python** — core logic
- **Streamlit** — interactive web UI
- **NumPy** — numerical computation
- **Matplotlib** — diagram rendering

## Notes on scope

This uses a constant relative volatility model, which is standard for
coursework and near-ideal binary systems. Real VLE data (especially near
azeotropes) deviates from this assumption — an area for future extension
using actual VLE datasets or activity-coefficient models.

## Author

Built by **Yashvardhan** || Chemical Engineering, BIT Mesra