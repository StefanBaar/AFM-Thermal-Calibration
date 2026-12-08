"""Offline HTML, PDF and PNG export, independent of a browser or Kaleido."""
import io, json, zipfile, html, textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import ScalarFormatter


def static_figure(plot, title):
    fig, ax = plt.subplots(figsize=(10, 5.5), layout='constrained')
    for t in plot.data:
        x, y = list(t.x), np.asarray(t.y, dtype=float)
        style = dict(label=t.name or '', linewidth=1.05)
        dash = getattr(t.line, 'dash', None)
        style['linestyle'] = {'dash':'--','dot':':','dashdot':'-.','longdash':'--'}.get(dash,'-')
        if 'markers' in (t.mode or ''): style['marker']='o'; style['markersize']=3
        if t.mode == 'markers': style['linestyle']='None'
        ax.plot(x, y, **style)
    for shape in plot.layout.shapes or []:
        if shape.type == 'rect':
            ax.axvspan(shape.x0, shape.x1, color=shape.fillcolor or 'gray', alpha=shape.opacity or .12)
        elif shape.type == 'line':
            if shape.xref == 'x domain': ax.axhline(shape.y0, color='gray', linestyle='--', linewidth=.9)
            elif shape.yref == 'y domain': ax.axvline(shape.x0, color='gray', linestyle='--', linewidth=.9)
    for axis, getter in [(plot.layout.xaxis, ax.set_xscale), (plot.layout.yaxis, ax.set_yscale)]:
        if axis.type == 'log': getter('log')
    ax.set_xlabel(plot.layout.xaxis.title.text or '')
    ax.set_ylabel(plot.layout.yaxis.title.text or '')
    ax.set_title(title, loc='left', fontweight='bold')
    ax.grid(alpha=.18); ax.legend(fontsize=8, loc='best')
    if len(plot.data) and len(plot.data[0].x) and isinstance(plot.data[0].x[0], str):
        ax.tick_params(axis='x', labelrotation=35, labelsize=8)
    return fig


def png_zip(plots):
    out=io.BytesIO()
    with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
        for key, (title, plot) in plots.items():
            fig=static_figure(plot,title); b=io.BytesIO()
            try: fig.savefig(b,format='png',dpi=200); z.writestr(key+'.png',b.getvalue())
            finally: plt.close(fig)
    return out.getvalue()


def html_report(plots, table, settings, warnings):
    text=['<!doctype html><html lang="en"><meta charset="utf-8"><title>AFM thermal calibration</title>',
          '<style>body{font:15px system-ui,sans-serif;max-width:1200px;margin:32px auto;padding:0 18px;color:#18232c}table{border-collapse:collapse;font-size:12px}td,th{padding:6px;border:1px solid #ddd}pre{white-space:pre-wrap}h2{margin-top:32px}.scroll{overflow:auto}</style>',
          '<h1>AFM thermal calibration</h1><p>One-sided PSD; provisional SHO calibration. Not an instrument certification.</p>',
          '<h2>Quality notes</h2><ul>'+''.join('<li>'+html.escape(str(w))+'</li>' for w in warnings)+'</ul>',
          '<h2>Results</h2><div class="scroll">'+table.to_html(index=False,escape=True,float_format=lambda x:f'{x:.6g}')+'</div>']
    for i,(title,plot) in enumerate(plots.values()):
        text += ['<h2>'+html.escape(title)+'</h2>',plot.to_html(full_html=False,include_plotlyjs=(i==0),config={'responsive':True})]
    text += ['<h2>Settings and provenance</h2><pre>'+html.escape(json.dumps(settings,indent=2,default=str))+'</pre></html>']
    return '\n'.join(text).encode('utf-8')


def pdf_report(plots,table,settings,warnings):
    out=io.BytesIO()
    with PdfPages(out) as pdf:
        lines=['AFM thermal calibration','Provisional SHO analysis | k in N/m','', 'Results (per file):']
        for _,r in table.iterrows():
            lines += [str(r['file']),f"  k={r['k_N_m']:.6g}; uncorrected={r['apparent_k_N_m']:.6g}; f0={r['f0_Hz']/1000:.4g} kHz; Q={r['Q']:.4g}"]
        lines += ['', 'Quality notes:']+list(warnings)+['','Settings:']+json.dumps(settings,indent=2,default=str).splitlines()
        wrapped=[l for line in lines for l in (textwrap.wrap(str(line),100,replace_whitespace=False) or [''])]
        for start in range(0,len(wrapped),43):
            fig=plt.figure(figsize=(8.27,11.69)); fig.text(.08,.95,'AFM6  /  THERMAL CALIBRATION',fontsize=10,weight='bold',color='#246079')
            fig.text(.08,.91,'\n'.join(wrapped[start:start+43]),va='top',fontsize=9, family='monospace',linespacing=1.5)
            fig.text(.08,.04,'Settings and results  •  Page '+str(start//43+1),fontsize=8,color='#555555')
            pdf.savefig(fig); plt.close(fig)
        for title, plot in plots.values():
            fig=static_figure(plot,title); pdf.savefig(fig); plt.close(fig)
    return out.getvalue()
