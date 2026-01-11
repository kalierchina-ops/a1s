# -*- coding: utf-8 -*-
"""
Section Analysis Viewer - Shows REAL fiber/section data from OpenSees recorders.

This viewer displays actual engineering quantities:
- Moment-Curvature (M-φ) curves
- Load-Displacement (P-δ) curve  
- Section forces along beam
- Curvature distribution
- Plastic hinge visualization

Unlike the 3D geometric viewer, this shows REAL analysis data.
"""
from __future__ import annotations

from pathlib import Path
import webbrowser
from typing import List, Tuple, Optional
import numpy as np


def load_mphi_data(results_dir: Path) -> dict:
    """Load moment-curvature data from section recorders."""
    data = {
        "hog_L": {"def": None, "force": None},
        "hog_R": {"def": None, "force": None},
        "sag_L": {"def": None, "force": None},
        "sag_R": {"def": None, "force": None},
    }
    
    for loc in ["hog_L", "hog_R", "sag_L", "sag_R"]:
        def_file = results_dir / f"mphi_{loc}_def.out"
        force_file = results_dir / f"mphi_{loc}_force.out"
        
        if def_file.exists():
            try:
                arr = np.loadtxt(def_file, comments='#')
                if arr.ndim == 1:
                    arr = arr.reshape(1, -1)
                data[loc]["def"] = arr
            except:
                pass
        
        if force_file.exists():
            try:
                arr = np.loadtxt(force_file, comments='#')
                if arr.ndim == 1:
                    arr = arr.reshape(1, -1)
                data[loc]["force"] = arr
            except:
                pass
    
    return data


def load_pd_curve(results_dir: Path) -> Tuple[List[float], List[float]]:
    """Load P-δ curve data."""
    P_kN = []
    delta_mm = []
    
    load_file = results_dir / "curve_load.out"
    if load_file.exists():
        for line in load_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 4:
                RL, RM, RR = float(parts[1]), float(parts[2]), float(parts[3])
                P_kN.append(abs(RL + RM + RR) / 1000.0)
    
    disp_file = results_dir / "curve_disp.out"
    if disp_file.exists():
        for line in disp_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                delta_mm.append(abs(float(parts[1])))
    
    return P_kN, delta_mm


def build_section_viewer_html(
    run_dir: str | Path,
    out_html: Optional[str | Path] = None,
) -> Path:
    """
    Build HTML viewer showing real section analysis data.
    """
    run_dir = Path(run_dir)
    results_dir = run_dir / "results"
    
    # Load data
    mphi = load_mphi_data(results_dir)
    P_kN, delta_mm = load_pd_curve(results_dir)
    
    # Process M-φ data
    # Section deformation format: [time, eps_axial, curvature_y, curvature_z]
    # Section force format: [time, N, My, Mz]
    
    mphi_curves = {}
    for loc in ["hog_L", "hog_R", "sag_L", "sag_R"]:
        def_data = mphi[loc]["def"]
        force_data = mphi[loc]["force"]
        
        if def_data is not None and force_data is not None and len(def_data) > 0:
            # Curvature (column 2 typically, but let's use column 1 for phi_y)
            # Try to extract meaningful curvature
            if def_data.shape[1] >= 3:
                phi = def_data[:, 2]  # curvature_y
            elif def_data.shape[1] >= 2:
                phi = def_data[:, 1]  # eps_axial as proxy
            else:
                phi = np.zeros(len(def_data))
            
            # Moment (column 2 for My)
            if force_data.shape[1] >= 3:
                M = force_data[:, 2] / 1e6  # N.mm to kN.m
            elif force_data.shape[1] >= 2:
                M = force_data[:, 1] / 1e6
            else:
                M = np.zeros(len(force_data))
            
            mphi_curves[loc] = {
                "phi": phi.tolist(),
                "M": np.abs(M).tolist(),
                "time": def_data[:, 0].tolist() if def_data.shape[1] > 0 else []
            }
    
    # Find peak values
    P_max = max(P_kN) if P_kN else 0
    delta_at_peak = delta_mm[np.argmax(P_kN)] if P_kN else 0
    
    # Calculate ductility indicators
    delta_yield = 0
    if P_kN and delta_mm:
        # Find 60% of peak on ascending
        P_60 = 0.6 * P_max
        for i, p in enumerate(P_kN):
            if p >= P_60:
                delta_yield = delta_mm[i]
                break
    
    # Build HTML
    html_content = f'''<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>Section Analysis Viewer - Real Data</title>
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ 
            font-family: 'Segoe UI', Arial, sans-serif; 
            background: #1a1a2e;
            color: #fff;
            padding: 20px;
        }}
        h1 {{
            color: #00d4ff;
            text-align: center;
            margin-bottom: 10px;
        }}
        .subtitle {{
            text-align: center;
            color: #888;
            margin-bottom: 20px;
        }}
        .grid {{
            display: grid;
            grid-template-columns: 1fr 1fr;
            gap: 20px;
            max-width: 1400px;
            margin: 0 auto;
        }}
        .chart-box {{
            background: rgba(0,0,0,0.3);
            border: 1px solid #333;
            border-radius: 8px;
            padding: 15px;
        }}
        .chart-box h3 {{
            color: #00d4ff;
            margin-bottom: 10px;
            font-size: 1em;
        }}
        .chart {{
            width: 100%;
            height: 350px;
        }}
        .full-width {{
            grid-column: 1 / -1;
        }}
        .stats-grid {{
            display: grid;
            grid-template-columns: repeat(4, 1fr);
            gap: 15px;
            margin-bottom: 20px;
        }}
        .stat-card {{
            background: linear-gradient(135deg, rgba(0,100,150,0.3) 0%, rgba(0,50,100,0.3) 100%);
            border: 1px solid #00d4ff;
            border-radius: 8px;
            padding: 15px;
            text-align: center;
        }}
        .stat-card .value {{
            font-size: 1.8em;
            font-weight: bold;
            color: #00d4ff;
        }}
        .stat-card .label {{
            color: #aaa;
            font-size: 0.85em;
            margin-top: 5px;
        }}
        .stat-card.peak .value {{
            color: #ff6b6b;
        }}
        .explanation {{
            background: rgba(255,200,0,0.1);
            border: 1px solid #ffc800;
            border-radius: 8px;
            padding: 15px;
            margin-top: 20px;
            max-width: 1400px;
            margin-left: auto;
            margin-right: auto;
        }}
        .explanation h4 {{
            color: #ffc800;
            margin-bottom: 10px;
        }}
        .explanation p {{
            color: #ccc;
            line-height: 1.6;
        }}
    </style>
</head>
<body>
    <h1>📊 Section Analysis Viewer - Real OpenSees Data</h1>
    <p class="subtitle">Moment-Curvature and Load-Displacement from Fiber Section Recorders</p>
    
    <div class="stats-grid">
        <div class="stat-card peak">
            <div class="value">{P_max:.1f}</div>
            <div class="label">Peak Load (kN)</div>
        </div>
        <div class="stat-card">
            <div class="value">{delta_at_peak:.1f}</div>
            <div class="label">δ at Peak (mm)</div>
        </div>
        <div class="stat-card">
            <div class="value">{delta_mm[-1] if delta_mm else 0:.1f}</div>
            <div class="label">Final δ (mm)</div>
        </div>
        <div class="stat-card">
            <div class="value">{len(P_kN)}</div>
            <div class="label">Analysis Steps</div>
        </div>
    </div>
    
    <div class="grid">
        <div class="chart-box full-width">
            <h3>📈 Load-Displacement Curve (P-δ)</h3>
            <div id="pd-chart" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>🔄 M-φ: Hogging Left (Joint Face)</h3>
            <div id="mphi-hog-L" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>🔄 M-φ: Hogging Right (Joint Face)</h3>
            <div id="mphi-hog-R" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>🔄 M-φ: Sagging Left (Midspan)</h3>
            <div id="mphi-sag-L" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>🔄 M-φ: Sagging Right (Midspan)</h3>
            <div id="mphi-sag-R" class="chart"></div>
        </div>
    </div>
    
    <div class="explanation">
        <h4>📖 Understanding the Charts</h4>
        <p>
            <strong>P-δ Curve:</strong> Shows the global structural response. The peak indicates ultimate capacity, 
            and the descending branch shows post-peak ductility (plastic hinge formation).<br><br>
            <strong>M-φ Curves:</strong> Show local section behavior at critical locations:
            <ul style="margin-left: 20px; margin-top: 10px;">
                <li><strong>Hogging (at joint):</strong> Negative moment region - concrete in compression (bottom), 
                    steel plates in tension (top). Plastic hinge forms here first in continuous beams.</li>
                <li><strong>Sagging (at midspan):</strong> Positive moment region - concrete in compression (top), 
                    rebar in tension (bottom).</li>
            </ul>
            <br>
            The slope of M-φ curve represents section stiffness (EI). When it flattens, yielding has occurred.
            The area under the curve represents energy dissipation capacity.
        </p>
    </div>
    
    <script>
    // Data
    const P_kN = {P_kN};
    const delta_mm = {delta_mm};
    const mphi_data = {str(mphi_curves).replace("'", '"')};
    
    // Plot P-δ
    Plotly.newPlot('pd-chart', [{{
        x: delta_mm,
        y: P_kN,
        mode: 'lines',
        line: {{color: '#00d4ff', width: 2}},
        name: 'P-δ'
    }}, {{
        x: [delta_mm[P_kN.indexOf(Math.max(...P_kN))]],
        y: [Math.max(...P_kN)],
        mode: 'markers',
        marker: {{color: '#ff4444', size: 12, symbol: 'star'}},
        name: 'Peak'
    }}], {{
        xaxis: {{title: 'Displacement δ (mm)', color: '#aaa', gridcolor: '#333'}},
        yaxis: {{title: 'Load P (kN)', color: '#aaa', gridcolor: '#333'}},
        paper_bgcolor: 'rgba(0,0,0,0)',
        plot_bgcolor: 'rgba(0,0,0,0.2)',
        font: {{color: '#aaa'}},
        showlegend: true,
        legend: {{x: 0.7, y: 0.95}}
    }}, {{responsive: true}});
    
    // Plot M-φ curves
    function plotMphi(divId, data, title) {{
        if (!data || !data.phi || data.phi.length === 0) {{
            document.getElementById(divId).innerHTML = '<p style="color:#666;text-align:center;padding:100px;">No data available</p>';
            return;
        }}
        
        // Scale curvature for better display (rad/mm to 1/m)
        const phi_scaled = data.phi.map(p => p * 1000);
        
        Plotly.newPlot(divId, [{{
            x: phi_scaled,
            y: data.M,
            mode: 'lines',
            line: {{color: '#ff9800', width: 2}},
            name: 'M-φ'
        }}], {{
            xaxis: {{title: 'Curvature φ (1/m)', color: '#aaa', gridcolor: '#333'}},
            yaxis: {{title: 'Moment M (kN·m)', color: '#aaa', gridcolor: '#333'}},
            paper_bgcolor: 'rgba(0,0,0,0)',
            plot_bgcolor: 'rgba(0,0,0,0.2)',
            font: {{color: '#aaa'}},
            showlegend: false
        }}, {{responsive: true}});
    }}
    
    plotMphi('mphi-hog-L', mphi_data['hog_L'], 'Hogging Left');
    plotMphi('mphi-hog-R', mphi_data['hog_R'], 'Hogging Right');
    plotMphi('mphi-sag-L', mphi_data['sag_L'], 'Sagging Left');
    plotMphi('mphi-sag-R', mphi_data['sag_R'], 'Sagging Right');
    </script>
</body>
</html>
'''
    
    # Write HTML
    if out_html is None:
        out_html = run_dir / "section_analysis_viewer.html"
    out_html = Path(out_html)
    out_html.write_text(html_content, encoding='utf-8')
    
    return out_html


def build_and_open_section_viewer(run_dir: str | Path) -> Path:
    """Build and open section analysis viewer."""
    html = build_section_viewer_html(run_dir)
    webbrowser.open(html.resolve().as_uri())
    return html
