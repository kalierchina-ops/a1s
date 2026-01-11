# -*- coding: utf-8 -*-
"""
Bolt Analysis Viewer - Shows bolt/anchor behavior from OpenSees analysis.

Displays:
- Bolt shear force vs global displacement
- Bolt slip (deformation) vs global displacement  
- Top anchor force vs displacement
- Comparison with theoretical capacity
- Clear indicators of bolt engagement

This viewer proves that bolts are working in the model!
"""
from __future__ import annotations

from pathlib import Path
import webbrowser
from typing import List, Tuple, Optional
import numpy as np


def load_bolt_data(results_dir: Path) -> dict:
    """Load bolt force and deformation data."""
    data = {
        "web_bolt": {"force": None, "def": None},
        "top_anchor": {"force": None, "def": None},
        "gap": {"bot_stress": None, "top_stress": None},
    }
    
    # Web bolt data
    bolt_force_file = results_dir / "forensic" / "bolt_force.out"
    bolt_def_file = results_dir / "forensic" / "bolt_def.out"
    
    # Alternative location
    if not bolt_force_file.exists():
        bolt_force_file = results_dir / "bolt_force.out"
    if not bolt_def_file.exists():
        bolt_def_file = results_dir / "bolt_firstrow_def.out"
    
    if bolt_force_file.exists():
        try:
            arr = np.loadtxt(bolt_force_file, comments='#')
            if arr.ndim == 1:
                arr = arr.reshape(1, -1)
            data["web_bolt"]["force"] = arr
        except Exception as e:
            print(f"Warning: Could not load bolt force: {e}")
    
    if bolt_def_file.exists():
        try:
            arr = np.loadtxt(bolt_def_file, comments='#')
            if arr.ndim == 1:
                arr = arr.reshape(1, -1)
            data["web_bolt"]["def"] = arr
        except Exception as e:
            print(f"Warning: Could not load bolt def: {e}")
    
    # Top anchor data
    anchor_force_file = results_dir / "forensic" / "top_anchor_force.out"
    anchor_def_file = results_dir / "forensic" / "top_anchor_def.out"
    
    if anchor_force_file.exists():
        try:
            arr = np.loadtxt(anchor_force_file, comments='#')
            if arr.ndim == 1:
                arr = arr.reshape(1, -1)
            data["top_anchor"]["force"] = arr
        except Exception as e:
            print(f"Warning: Could not load anchor force: {e}")
    
    if anchor_def_file.exists():
        try:
            arr = np.loadtxt(anchor_def_file, comments='#')
            if arr.ndim == 1:
                arr = arr.reshape(1, -1)
            data["top_anchor"]["def"] = arr
        except Exception as e:
            print(f"Warning: Could not load anchor def: {e}")
    
    # Gap stress data
    gap_bot_file = results_dir / "forensic" / "gap_bot_stress.out"
    gap_top_file = results_dir / "forensic" / "gap_top_stress.out"
    
    if gap_bot_file.exists():
        try:
            arr = np.loadtxt(gap_bot_file, comments='#')
            if arr.ndim == 1:
                arr = arr.reshape(1, -1)
            data["gap"]["bot_stress"] = arr
        except Exception as e:
            print(f"Warning: Could not load gap bot stress: {e}")
    
    if gap_top_file.exists():
        try:
            arr = np.loadtxt(gap_top_file, comments='#')
            if arr.ndim == 1:
                arr = arr.reshape(1, -1)
            data["gap"]["top_stress"] = arr
        except Exception as e:
            print(f"Warning: Could not load gap top stress: {e}")
    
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


def build_bolt_viewer_html(
    run_dir: str | Path,
    out_html: Optional[str | Path] = None,
) -> Path:
    """Build HTML viewer showing bolt analysis data."""
    run_dir = Path(run_dir)
    results_dir = run_dir / "results"
    
    # Load data
    bolt_data = load_bolt_data(results_dir)
    P_kN, delta_mm = load_pd_curve(results_dir)
    
    # Process web bolt data
    web_bolt_force_x = []
    web_bolt_force_y = []
    web_bolt_force_z = []
    web_bolt_slip_x = []
    web_bolt_slip_y = []
    web_bolt_slip_z = []
    bolt_time = []
    
    if bolt_data["web_bolt"]["force"] is not None:
        arr = bolt_data["web_bolt"]["force"]
        bolt_time = arr[:, 0].tolist()
        # zeroLength force output: [time, f1, f2, f3, f1', f2', f3'] 
        # or [time, fx, fy, fz] depending on recorder
        if arr.shape[1] >= 4:
            web_bolt_force_x = np.abs(arr[:, 1]).tolist()  # X shear
            web_bolt_force_y = np.abs(arr[:, 2]).tolist()  # Y (vertical)
            web_bolt_force_z = np.abs(arr[:, 3]).tolist()  # Z shear
    
    if bolt_data["web_bolt"]["def"] is not None:
        arr = bolt_data["web_bolt"]["def"]
        if arr.shape[1] >= 4:
            web_bolt_slip_x = arr[:, 1].tolist()  # X slip (mm)
            web_bolt_slip_y = arr[:, 2].tolist()  # Y slip
            web_bolt_slip_z = arr[:, 3].tolist()  # Z slip
    
    # Process top anchor data
    anchor_force_x = []
    anchor_force_y = []
    anchor_force_z = []
    anchor_slip_x = []
    anchor_slip_y = []
    anchor_slip_z = []
    anchor_time = []
    
    if bolt_data["top_anchor"]["force"] is not None:
        arr = bolt_data["top_anchor"]["force"]
        anchor_time = arr[:, 0].tolist()
        if arr.shape[1] >= 4:
            anchor_force_x = np.abs(arr[:, 1]).tolist()
            anchor_force_y = np.abs(arr[:, 2]).tolist()  # Tension
            anchor_force_z = np.abs(arr[:, 3]).tolist()
    
    if bolt_data["top_anchor"]["def"] is not None:
        arr = bolt_data["top_anchor"]["def"]
        if arr.shape[1] >= 4:
            anchor_slip_x = arr[:, 1].tolist()
            anchor_slip_y = arr[:, 2].tolist()
            anchor_slip_z = arr[:, 3].tolist()
    
    # Calculate statistics
    max_bolt_force_x = max(web_bolt_force_x) if web_bolt_force_x else 0
    max_bolt_force_z = max(web_bolt_force_z) if web_bolt_force_z else 0
    max_bolt_slip_x = max(np.abs(web_bolt_slip_x)) if web_bolt_slip_x else 0
    max_anchor_force_y = max(anchor_force_y) if anchor_force_y else 0
    max_anchor_slip_y = max(np.abs(anchor_slip_y)) if anchor_slip_y else 0
    
    # Check if bolts are working
    bolt_engaged = max_bolt_force_x > 100 or max_bolt_force_z > 100  # > 100 N
    anchor_engaged = max_anchor_force_y > 100
    
    # Align delta_mm with bolt data (same length)
    n_bolt = len(bolt_time)
    n_delta = len(delta_mm)
    if n_bolt > 0 and n_delta > 0:
        # Interpolate or truncate
        if n_bolt <= n_delta:
            delta_for_bolt = delta_mm[:n_bolt]
        else:
            delta_for_bolt = delta_mm + [delta_mm[-1]] * (n_bolt - n_delta)
    else:
        delta_for_bolt = list(range(n_bolt)) if n_bolt > 0 else []
    
    n_anchor = len(anchor_time)
    if n_anchor > 0 and n_delta > 0:
        if n_anchor <= n_delta:
            delta_for_anchor = delta_mm[:n_anchor]
        else:
            delta_for_anchor = delta_mm + [delta_mm[-1]] * (n_anchor - n_delta)
    else:
        delta_for_anchor = list(range(n_anchor)) if n_anchor > 0 else []
    
    # Status indicators
    bolt_status = "✅ ENGAGED" if bolt_engaged else "❌ NOT ENGAGED"
    bolt_status_color = "#00ff00" if bolt_engaged else "#ff4444"
    anchor_status = "✅ ENGAGED" if anchor_engaged else "❌ NOT ENGAGED"
    anchor_status_color = "#00ff00" if anchor_engaged else "#ff4444"
    
    # Build HTML
    html_content = f'''<!DOCTYPE html>
<html>
<head>
    <meta charset="UTF-8">
    <title>Bolt Analysis Viewer - Connection Behavior</title>
    <script src="https://cdn.plot.ly/plotly-latest.min.js"></script>
    <style>
        * {{ margin: 0; padding: 0; box-sizing: border-box; }}
        body {{ 
            font-family: 'Segoe UI', Arial, sans-serif; 
            background: linear-gradient(135deg, #1a1a2e 0%, #16213e 100%);
            color: #fff;
            padding: 20px;
            min-height: 100vh;
        }}
        h1 {{
            color: #00d4ff;
            text-align: center;
            margin-bottom: 10px;
            font-size: 1.8em;
        }}
        .subtitle {{
            text-align: center;
            color: #888;
            margin-bottom: 20px;
        }}
        .status-grid {{
            display: grid;
            grid-template-columns: repeat(2, 1fr);
            gap: 20px;
            max-width: 800px;
            margin: 0 auto 30px auto;
        }}
        .status-card {{
            background: rgba(0,0,0,0.4);
            border-radius: 12px;
            padding: 20px;
            text-align: center;
            border: 2px solid;
        }}
        .status-card h3 {{
            font-size: 1.1em;
            margin-bottom: 10px;
        }}
        .status-card .status {{
            font-size: 1.5em;
            font-weight: bold;
            margin-bottom: 10px;
        }}
        .status-card .details {{
            font-size: 0.9em;
            color: #aaa;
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
            height: 300px;
        }}
        .full-width {{
            grid-column: 1 / -1;
        }}
        .explanation {{
            background: rgba(0,100,200,0.1);
            border: 1px solid #00d4ff;
            border-radius: 8px;
            padding: 20px;
            margin-top: 30px;
            max-width: 1400px;
            margin-left: auto;
            margin-right: auto;
        }}
        .explanation h4 {{
            color: #00d4ff;
            margin-bottom: 15px;
        }}
        .explanation ul {{
            margin-left: 20px;
            line-height: 1.8;
        }}
        .explanation li {{
            color: #ccc;
        }}
        .highlight {{
            color: #ffc800;
            font-weight: bold;
        }}
        .no-data {{
            text-align: center;
            padding: 50px;
            color: #888;
            font-style: italic;
        }}
    </style>
</head>
<body>
    <h1>🔩 Bolt & Anchor Analysis Viewer</h1>
    <p class="subtitle">Connection Element Behavior from OpenSees Analysis</p>
    
    <div class="status-grid">
        <div class="status-card" style="border-color: {bolt_status_color}">
            <h3>Web Bolts (Shear)</h3>
            <div class="status" style="color: {bolt_status_color}">{bolt_status}</div>
            <div class="details">
                Max Shear Force (X): <strong>{max_bolt_force_x/1000:.2f} kN</strong><br>
                Max Shear Force (Z): <strong>{max_bolt_force_z/1000:.2f} kN</strong><br>
                Max Slip: <strong>{max_bolt_slip_x:.3f} mm</strong>
            </div>
        </div>
        <div class="status-card" style="border-color: {anchor_status_color}">
            <h3>Top Anchors (Tension)</h3>
            <div class="status" style="color: {anchor_status_color}">{anchor_status}</div>
            <div class="details">
                Max Tension Force: <strong>{max_anchor_force_y/1000:.2f} kN</strong><br>
                Max Uplift: <strong>{max_anchor_slip_y:.3f} mm</strong>
            </div>
        </div>
    </div>
    
    <div class="grid">
        <div class="chart-box">
            <h3>📊 Web Bolt Shear Force vs Displacement</h3>
            <div id="bolt-force-chart" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>📊 Web Bolt Slip vs Displacement</h3>
            <div id="bolt-slip-chart" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>📊 Top Anchor Force vs Displacement</h3>
            <div id="anchor-force-chart" class="chart"></div>
        </div>
        
        <div class="chart-box">
            <h3>📊 Top Anchor Slip vs Displacement</h3>
            <div id="anchor-slip-chart" class="chart"></div>
        </div>
        
        <div class="chart-box full-width">
            <h3>📈 Global P-δ Curve (Reference)</h3>
            <div id="pd-chart" class="chart"></div>
        </div>
    </div>
    
    <div class="explanation">
        <h4>📖 How to Interpret These Results</h4>
        <ul>
            <li><span class="highlight">ENGAGED</span> means the bolt/anchor is carrying significant load (> 0.1 kN)</li>
            <li><span class="highlight">Web Bolt Shear</span>: Resists horizontal sliding between plate and concrete. Should increase with load.</li>
            <li><span class="highlight">Top Anchor Tension</span>: Resists uplift/prying of top plate. Active mainly after concrete cracking.</li>
            <li><span class="highlight">Slip</span>: Relative displacement between plate and concrete. Small slip (< 1mm) is normal.</li>
            <li>If bolts show <span class="highlight">NOT ENGAGED</span>:
                <ul>
                    <li>Check that bolts are defined in config (web_bolts.pattern, top_anchors.pattern)</li>
                    <li>Check bolt stiffness is not too low (k < 1000 N/mm may be invisible)</li>
                    <li>Check that plate extent covers the bolt locations</li>
                </ul>
            </li>
        </ul>
    </div>
    
    <script>
    const delta_bolt = {delta_for_bolt};
    const delta_anchor = {delta_for_anchor};
    const delta_mm = {delta_mm};
    const P_kN = {P_kN};
    
    const bolt_force_x = {web_bolt_force_x if web_bolt_force_x else []};
    const bolt_force_z = {web_bolt_force_z if web_bolt_force_z else []};
    const bolt_slip_x = {web_bolt_slip_x if web_bolt_slip_x else []};
    const bolt_slip_z = {web_bolt_slip_z if web_bolt_slip_z else []};
    
    const anchor_force_y = {anchor_force_y if anchor_force_y else []};
    const anchor_slip_y = {anchor_slip_y if anchor_slip_y else []};
    
    const plotLayout = {{
        paper_bgcolor: 'rgba(0,0,0,0)',
        plot_bgcolor: 'rgba(0,0,0,0.3)',
        font: {{color: '#aaa'}},
        margin: {{l: 60, r: 20, t: 30, b: 50}},
        showlegend: true,
        legend: {{x: 0.02, y: 0.98, bgcolor: 'rgba(0,0,0,0.5)'}}
    }};
    
    // Bolt force chart
    if (bolt_force_x.length > 0) {{
        Plotly.newPlot('bolt-force-chart', [
            {{x: delta_bolt, y: bolt_force_x.map(f => f/1000), mode: 'lines', name: 'Fx (X-shear)', line: {{color: '#ff6b6b'}}}},
            {{x: delta_bolt, y: bolt_force_z.map(f => f/1000), mode: 'lines', name: 'Fz (Z-shear)', line: {{color: '#4ecdc4'}}}}
        ], {{
            ...plotLayout,
            xaxis: {{title: 'Displacement δ (mm)', gridcolor: '#333'}},
            yaxis: {{title: 'Bolt Force (kN)', gridcolor: '#333'}}
        }});
    }} else {{
        document.getElementById('bolt-force-chart').innerHTML = '<p class="no-data">No web bolt force data available.<br>Check that web_bolts are defined in config.</p>';
    }}
    
    // Bolt slip chart
    if (bolt_slip_x.length > 0) {{
        Plotly.newPlot('bolt-slip-chart', [
            {{x: delta_bolt, y: bolt_slip_x, mode: 'lines', name: 'Slip X', line: {{color: '#ff6b6b'}}}},
            {{x: delta_bolt, y: bolt_slip_z, mode: 'lines', name: 'Slip Z', line: {{color: '#4ecdc4'}}}}
        ], {{
            ...plotLayout,
            xaxis: {{title: 'Displacement δ (mm)', gridcolor: '#333'}},
            yaxis: {{title: 'Bolt Slip (mm)', gridcolor: '#333'}}
        }});
    }} else {{
        document.getElementById('bolt-slip-chart').innerHTML = '<p class="no-data">No web bolt slip data available.</p>';
    }}
    
    // Anchor force chart
    if (anchor_force_y.length > 0) {{
        Plotly.newPlot('anchor-force-chart', [
            {{x: delta_anchor, y: anchor_force_y.map(f => f/1000), mode: 'lines', name: 'Tension (Y)', line: {{color: '#ffd93d'}}}}
        ], {{
            ...plotLayout,
            xaxis: {{title: 'Displacement δ (mm)', gridcolor: '#333'}},
            yaxis: {{title: 'Anchor Force (kN)', gridcolor: '#333'}}
        }});
    }} else {{
        document.getElementById('anchor-force-chart').innerHTML = '<p class="no-data">No top anchor force data available.<br>Check that top_anchors are defined in config.</p>';
    }}
    
    // Anchor slip chart
    if (anchor_slip_y.length > 0) {{
        Plotly.newPlot('anchor-slip-chart', [
            {{x: delta_anchor, y: anchor_slip_y, mode: 'lines', name: 'Uplift (Y)', line: {{color: '#ffd93d'}}}}
        ], {{
            ...plotLayout,
            xaxis: {{title: 'Displacement δ (mm)', gridcolor: '#333'}},
            yaxis: {{title: 'Anchor Slip (mm)', gridcolor: '#333'}}
        }});
    }} else {{
        document.getElementById('anchor-slip-chart').innerHTML = '<p class="no-data">No top anchor slip data available.</p>';
    }}
    
    // P-δ curve
    if (P_kN.length > 0) {{
        Plotly.newPlot('pd-chart', [
            {{x: delta_mm, y: P_kN, mode: 'lines', name: 'P-δ', line: {{color: '#00d4ff', width: 2}}}}
        ], {{
            ...plotLayout,
            xaxis: {{title: 'Displacement δ (mm)', gridcolor: '#333'}},
            yaxis: {{title: 'Load P (kN)', gridcolor: '#333'}}
        }});
    }}
    </script>
</body>
</html>
'''
    
    # Write HTML
    if out_html is None:
        out_html = run_dir / "bolt_analysis_viewer.html"
    out_html = Path(out_html)
    out_html.write_text(html_content, encoding='utf-8')
    
    return out_html


def build_and_open_bolt_viewer(run_dir: str | Path) -> Path:
    """Build and open bolt analysis viewer."""
    html = build_bolt_viewer_html(run_dir)
    webbrowser.open(html.resolve().as_uri())
    return html
