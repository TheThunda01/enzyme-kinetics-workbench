"""Build an offline Plotly explorer from verified, saved profile tables.

The explorer changes only the displayed candidate curve; it does not refit data,
alter observations, or replace the archived analysis outputs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from kinetics import load_data  # noqa: E402


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_profiles(results_dir=ROOT / 'results'):
    results_dir = Path(results_dir)
    data, _ = load_data()
    summary = json.loads((results_dir / 'summary.json').read_text(encoding='utf-8'))
    with (results_dir / 'km_profiles.csv').open(newline='', encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle))
    expected = {(state,scope) for state in ('treated','untreated') for scope in ('full_range','low_range_only')}
    if {(r['state'],r['scope']) for r in rows} != expected:
        raise ValueError('Expected exactly four label/range profile groups')
    groups = []
    for state, scope in sorted(expected):
        selected = [r for r in rows if r['state'] == state and r['scope'] == scope]
        points = [{key: float(r[key]) for key in ('km','profile_vmax','rss','likelihood_ratio')} for r in selected]
        if len(points) < 3 or any(not math.isfinite(v) for p in points for v in p.values()):
            raise ValueError('Profiles need at least three finite rows')
        if any(p['km'] <= 0 or p['profile_vmax'] <= 0 or p['rss'] <= 0 or p['likelihood_ratio'] < 0 for p in points):
            raise ValueError('Profile parameters and RSS must be positive; likelihood ratios nonnegative')
        if any(a['km'] >= b['km'] for a,b in zip(points,points[1:])):
            raise ValueError('Profile Km values must be unique and strictly increasing')
        obs = data[data.state == state]
        included = obs if scope == 'full_range' else obs[obs.conc <= .11]
        fit = summary['fits'][state][scope]
        # Re-evaluate the objective from archived observations; table hashes alone
        # cannot detect a coordinated change to the table and its manifest.
        rss_best = math.fsum((float(r.rate)-fit['vmax']*float(r.conc)/(fit['km']+float(r.conc)))**2 for r in included.itertuples())
        if not math.isclose(rss_best, fit['rss'], rel_tol=2e-8, abs_tol=1e-6):
            raise ValueError('Saved best-fit RSS disagrees with the source observations')
        if fit['n'] != len(included):
            raise ValueError('Saved observation count disagrees with the selected range')
        for p in points:
            g = [float(s)/(p['km']+float(s)) for s in included.conc]
            conditional_v = math.fsum(a*float(b) for a,b in zip(g,included.rate))/math.fsum(a*a for a in g)
            rss = math.fsum((float(y)-p['profile_vmax']*a)**2 for y,a in zip(included.rate,g))
            lr = max(0., len(included)*math.log(rss/rss_best))
            if not (math.isclose(conditional_v,p['profile_vmax'],rel_tol=2e-8,abs_tol=1e-7)
                    and math.isclose(rss,p['rss'],rel_tol=2e-8,abs_tol=1e-6)
                    and math.isclose(lr,p['likelihood_ratio'],rel_tol=2e-7,abs_tol=2e-7)):
                raise ValueError('Saved profile does not reproduce the conditional fit/objective')
        groups.append({'key': state + '/' + scope, 'state': state, 'scope': scope,
                       'label': state + (' — all concentrations' if scope == 'full_range' else ' — concentrations ≤ 0.11 ppm'),
                       'fit': fit, 'points': points,
                       'observations': [{'row_id': int(r.row_id), 'concentration': float(r.conc),
                                         'rate': float(r.rate), 'included': scope == 'full_range' or r.conc <= .11}
                                        for r in obs.itertuples()]})
    return groups


TEMPLATE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Enzyme kinetics · Profile explorer</title><style>
* { box-sizing: border-box; }
body { margin: 0; background: #f3f6f8; color: #203449; font: 16px/1.5 system-ui,sans-serif; }
main { max-width: 1220px; margin: auto; padding: clamp(14px, 3vw, 32px); }
h1, h2 { line-height: 1.18; margin: 8px 0; text-wrap: balance; }
h1 { font-size: clamp(1.8rem, 4vw, 2.5rem); }
h2 { font-size: 1.35rem; margin-top: 1.5rem; }
p { max-width: 88ch; }
.eyebrow { color: #076762; font-weight: 700; letter-spacing: .05em; font-size: .8rem; }
.controls { display: grid; grid-template-columns: 1fr 1fr auto; gap: 18px; align-items: end;
  padding: 18px; border: 1px solid #ccd9df; border-radius: 8px; background: white; }
label { font-weight: 600; min-width: 0; }
select, button, input { display: block; width: 100%; min-width: 0; min-height: 44px; font: inherit;
  font-weight: 400; padding: 6px; margin: 6px 0 0; accent-color: #086965; }
select { border: 1px solid #748895; background: white; color: inherit; border-radius: 4px; }
button { background: #086965; color: white; font-weight: 600; border: none; border-radius: 4px; padding: 8px 16px; }
button, input, summary { cursor: pointer; }
:focus-visible { outline: 3px solid #175a90; outline-offset: 3px; }
output { float: right; color: #345660; font-variant-numeric: tabular-nums; }
#selection { padding: 12px 16px; background: #e0efed; border-left: 4px solid #086965; font-variant-numeric: tabular-nums; }
#curve, #profile { background: white; min-height: 380px; }
details { background: white; padding: 16px; margin-top: 18px; }
summary { font-weight: 650; }
.note { font-size: .93rem; color: #425767; }
table { border-collapse: collapse; table-layout: fixed; width: 100%; max-width: 580px; }
td, th { padding: 8px 4px; border-bottom: 1px solid #d1dce0; text-align: left; overflow-wrap: anywhere; }
pre { white-space: pre-wrap; overflow-wrap: anywhere; }
@media (max-width: 840px) {
  .controls { grid-template-columns: 1fr; gap: 12px; padding: 14px; }
  select { font-size: 1rem; }
}
</style><script>__PLOTLY__</script></head><body><main>
<div class="eyebrow">ENZYME KINETICS WORKBENCH · ARCHIVED DATA</div><h1>Different parameters can draw similar curves</h1>
<p>Choose one of the four saved fits. Move the slider to compare the selected curve with the best fit. Each saved half-saturation value (Km) has a corresponding estimate of the maximum rate (Vmax).</p>
<div class="controls">
  <label for="group">Saved fit<select id="group"></select></label>
  <label for="point">Profile point <output id="position" for="point" aria-hidden="true"></output>
    <input id="point" type="range" min="0" aria-label="Profile point"></label>
  <button type="button" id="reset">Return to best fit</button>
</div>
<p id="selection" aria-live="polite"></p>
<h2 id="curve-title">Observed rates and fitted curves</h2>
<div id="curve" role="region" aria-labelledby="curve-title"></div>
<h2 id="profile-title">How the parameters vary together</h2>
<div id="profile" role="region" aria-labelledby="profile-title"></div>
<p class="note">Click a profile point or use the slider. Faded crosses mark observations excluded from a low-range fit. Dotted curve segments lie outside the fitted concentration range. The cutoff is an approximate 95% profile criterion. Coverage has not been calibrated for this small sample. The cutoff does not give a confidence band for predicted rates.</p>
<details><summary>Values, assumptions and source record</summary><div id="values"></div>
<p>Rates are in counts/min/min, the change in radioactive count rate per minute. Concentration is in parts per million (ppm). The data do not establish independent biological replicates or a causal mechanism.</p>
<p>The profile assumes independent constant-variance Gaussian errors and the saturating mean curve. This viewer has no network calls. It uses saved numerical tables checked against the archived observations. This page includes Plotly __VERSION__ and the Plotly.js license header.</p><pre id="sources"></pre></details>
</main><script>
const groups=__DATA__,sources=__SOURCES__;
const choice=document.getElementById('group'), slider=document.getElementById('point');
groups.forEach((g,i) => choice.add(new Option(
  g.state + (g.scope === 'full_range' ? ' · full range' : ' · ≤ 0.11 ppm'), i
)));
const narrow = matchMedia('(max-width: 740px)');
document.getElementById('sources').textContent=JSON.stringify(sources,null,2);
const cfg={responsive:true,displaylogo:false,toImageButtonOptions:{format:'svg',filename:'kinetics-profile-view'}};
const theme={paper_bgcolor:'#fff',plot_bgcolor:'#fff',font:{family:'Arial,sans-serif',color:'#203449'},margin:{l:80,r:30,t:55,b:65},hovermode:'closest'};
function current(){return groups[+choice.value];}
function selectBest(){const g=current();slider.max=g.points.length-1;slider.value=g.points.reduce((best,p,i)=>p.likelihood_ratio<g.points[best].likelihood_ratio?i:best,0);render();}
function render(){const g=current(),p=g.points[+slider.value],f=g.fit;
const compact = narrow.matches;
const position = (+slider.value + 1) + ' of ' + g.points.length;
document.getElementById('position').value = position;
slider.setAttribute('aria-valuetext', position + ', Km ' + p.km.toPrecision(5) + ' ppm');
const compactMargin = {l:56,r:17,t:38,b:60};
const chartConfig = compact ? {...cfg, displayModeBar:false, scrollZoom:false} : cfg;
const obs=g.observations.filter(o=>o.included), excluded=g.observations.filter(o=>!o.included);
const low=f.concentration_min,high=f.concentration_max;
const x=Array.from({length:221},(_,i)=>1.1*i/220);
const predict=(v,k,s)=>v*s/(k+s);
const traces=[{x:obs.map(o=>o.concentration),y:obs.map(o=>o.rate),customdata:obs.map(o=>o.row_id),type:'scatter',mode:'markers',name:'Included observations',marker:{color:'#203449',size:9},hovertemplate:'Row %{customdata}<br>%{x:.3g} ppm<br>%{y:.4g} counts/min/min<extra></extra>'}];
if(excluded.length)traces.push({x:excluded.map(o=>o.concentration),y:excluded.map(o=>o.rate),type:'scatter',mode:'markers',name:'Excluded observations',marker:{color:'#8899a3',symbol:'x',size:9}});
for(const inside of [true,false]){const xx=x.filter(s=>(s>=low&&s<=high)===inside);if(!inside){
for(const bounds of [[0,low],[high,1.1]]){if(bounds[0]===bounds[1])continue;const xs=Array.from({length:65},(_,i)=>bounds[0]+(bounds[1]-bounds[0])*i/64);traces.push({x:xs,y:xs.map(s=>predict(p.profile_vmax,p.km,s)),type:'scatter',mode:'lines',name:'Outside fitted range',showlegend:bounds[0]===0,line:{color:'#c25e28',dash:'dot',width:2}});}}
else traces.push({x:xx,y:xx.map(s=>predict(p.profile_vmax,p.km,s)),type:'scatter',mode:'lines',name:'Selected profile curve',line:{color:'#c25e28',width:3}});}
traces.push({x:x.filter(s=>s>=low&&s<=high),y:x.filter(s=>s>=low&&s<=high).map(s=>predict(f.vmax,f.km,s)),type:'scatter',mode:'lines',name:'Best-fit curve',line:{color:'#007f7b',dash:'dash',width:2}});
Plotly.react('curve',traces,{...theme,margin:compact?{...compactMargin,t:130}:theme.margin,
  dragmode:compact?false:'zoom',xaxis:{title:{text:'Substrate concentration (ppm)'},range:[0,1.12]},yaxis:{title:{text:'Rate (counts/min/min)'},rangemode:'tozero'},legend:{orientation:compact?'v':'h',y:1.04,yanchor:'bottom',x:0,font:{size:12}},
  height:compact?480:410},chartConfig);
const km=g.points.map(q=>q.km),lr=g.points.map(q=>q.likelihood_ratio),vv=g.points.map(q=>q.profile_vmax);
// Label a few saved points explicitly so the logarithmic axes show complete values.
const ticks = (compact ? [0.1, 0.5, 0.9] : [0.05, 0.275, 0.5, 0.725, 0.95])
  .map(fraction => km[Math.round((km.length - 1) * fraction)]);
const logAxis = {
  type:'log', title:{text:'Candidate Km (ppm, log scale)',font:{size:compact?12:14}},
  tickmode:'array', tickvals:ticks, ticktext:ticks.map(value => value.toPrecision(3))
};
const dat=[{x:km,y:lr,type:'scatter',mode:'lines+markers',name:'Profile likelihood',marker:{size:4,color:'#007f7b'},line:{color:'#007f7b'},hovertemplate:'Km %{x:.5g} ppm<br>Likelihood ratio %{y:.5g}<extra></extra>'},{x:[p.km],y:[p.likelihood_ratio],type:'scatter',mode:'markers',showlegend:false,marker:{size:12,color:'#c25e28'}},{x:km,y:vv,xaxis:'x2',yaxis:'y2',type:'scatter',mode:'lines+markers',name:'Reoptimized Vmax',marker:{size:4,color:'#007f7b'},line:{color:'#007f7b'},hovertemplate:'Km %{x:.5g} ppm<br>Vmax %{y:.5g} counts/min/min<extra></extra>'},{x:[p.km],y:[p.profile_vmax],xaxis:'x2',yaxis:'y2',type:'scatter',mode:'markers',showlegend:false,marker:{size:12,color:'#c25e28'}}];
Plotly.react('profile',dat,{...theme,showlegend:false,height:compact?650:390,margin:compact?compactMargin:theme.margin,
  dragmode:compact?false:'zoom',
  grid:{rows:compact?2:1,columns:compact?1:2,ygap:0.27,pattern:'independent'},xaxis:{...logAxis},yaxis:{title:{text:'Likelihood-ratio statistic'},rangemode:'tozero'},xaxis2:{...logAxis},yaxis2:{title:{text:'Vmax (counts/min/min)'},rangemode:'tozero'},shapes:[{type:'line',xref:'x domain',x0:0,x1:1,yref:'y',y0:f.km_profile.cutoff,y1:f.km_profile.cutoff,line:{color:'#9b4c39',dash:'dash'}}],annotations:[{xref:'x domain',x:0.02,yref:'y',y:f.km_profile.cutoff,text:'Approximate 95% cutoff',showarrow:false,yshift:13,font:{size:11,color:'#9b4c39'}}]},chartConfig);
document.getElementById('selection').textContent=`Km = ${p.km.toPrecision(5)} ppm · Vmax = ${p.profile_vmax.toPrecision(6)} counts/min/min · likelihood ratio = ${p.likelihood_ratio.toPrecision(4)} · ${p.likelihood_ratio<=f.km_profile.cutoff?'within':'outside'} the profile cutoff`;
document.getElementById('values').innerHTML=`<table><caption>Saved fit and selected point</caption><tr><th>Included rows</th><td>${f.n}</td></tr><tr><th>Fitted range (ppm)</th><td>${low}–${high}</td></tr><tr><th>Residual sum of squares</th><td>${p.rss.toPrecision(7)}</td></tr><tr><th>Best-fit Km (ppm)</th><td>${f.km.toPrecision(7)}</td></tr><tr><th>Best-fit Vmax (counts/min/min)</th><td>${f.vmax.toPrecision(7)}</td></tr></table>`;
}
narrow.addEventListener('change', render);
choice.addEventListener('change',selectBest);slider.addEventListener('input',render);document.getElementById('reset').addEventListener('click',selectBest);
selectBest();document.getElementById('profile').on('plotly_click',event=>{const point=event.points[0];if(point.curveNumber===0||point.curveNumber===2){slider.value=point.pointIndex;render();}});
</script></body></html>'''


def build(results_dir, out):
    import plotly
    from plotly.offline import get_plotlyjs
    groups = load_profiles(results_dir)
    out = Path(out).resolve()
    if out == ROOT or out.is_relative_to(ROOT / 'data') or out.is_relative_to(Path(results_dir).resolve()):
        raise ValueError('Choose an output directory separate from source data and analysis results')
    out.mkdir(parents=True, exist_ok=True)
    sources = {p.relative_to(ROOT).as_posix() if p.is_relative_to(ROOT) else p.name: digest(p)
               for p in (ROOT/'data/puromycin.csv',Path(results_dir)/'summary.json',Path(results_dir)/'km_profiles.csv')}
    body = TEMPLATE.replace('__PLOTLY__',get_plotlyjs()).replace('__VERSION__',plotly.__version__)
    body = body.replace('__DATA__',json.dumps(groups,separators=(',',':')).replace('</','<\\/'))
    body = body.replace('__SOURCES__',json.dumps(sources,separators=(',',':')))
    (out/'profile-explorer.html').write_text(body,encoding='utf-8',newline='\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
    for g in groups:
        color='#007f7b' if g['state']=='treated' else '#b87824'
        style='-' if g['scope']=='full_range' else '--'
        axes[0].plot([p['km'] for p in g['points']],[p['likelihood_ratio'] for p in g['points']],color=color,ls=style,label=g['label'].replace(' — ',' / '))
        axes[1].plot([p['km'] for p in g['points']],[p['profile_vmax'] for p in g['points']],color=color,ls=style)
    axes[0].axhline(groups[0]['fit']['km_profile']['cutoff'],color='#586773',lw=.8,ls=':')
    axes[0].set(ylabel='Likelihood-ratio statistic',title='Conditional profile',ylim=(0,12))
    axes[1].set(ylabel='Reoptimized Vmax (counts/min/min)',title='Parameter tradeoff')
    for ax in axes:
        ax.set(xlabel='Candidate Km (ppm)',xscale='log')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(alpha=.15)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside lower center',ncol=2,fontsize=8,frameon=False)
    fig.savefig(out/'profile-preview.png',dpi=160)
    plt.close(fig)
    manifest={'schema_version':1,'input_sha256':sources,'builder_sha256':digest(__file__),
              'versions':{name:importlib.metadata.version(name) for name in ('plotly','numpy','matplotlib')},
              'profile_groups':len(groups),'profile_rows_checked':sum(len(g['points']) for g in groups),
              'checks':'All saved profile Vmax, RSS and likelihood ratios recomputed against archived observations before rendering.',
              'scope':'Visualization of saved conditional fits; no new fitting, biological inference, or interval calibration.',
              'output_sha256':{p.name:digest(p) for p in (out/'profile-explorer.html',out/'profile-preview.png')}}
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8',newline='\n')
    return manifest


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results-dir',type=Path,default=ROOT/'results')
    parser.add_argument('--out',type=Path,default=ROOT/'examples/profile-explorer')
    args=parser.parse_args()
    try:
        print(json.dumps(build(args.results_dir.resolve(),args.out),indent=2))
    except (OSError,ValueError,KeyError) as exc:
        parser.exit(2,f'Profile explorer stopped: {exc}\n')
