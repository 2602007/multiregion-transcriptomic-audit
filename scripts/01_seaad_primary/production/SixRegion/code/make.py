from pathlib import Path as P
import re,html,base64,csv,os,sys
import docx
from docx.shared import Pt,Inches,RGBColor
from docx.oxml import OxmlElement as E
from docx.oxml.ns import qn
def table(x):
 with open(x,encoding='utf-8') as f:return list(csv.reader(f,delimiter='\t'))
metrics={k:(v,f) for k,v,f in table('source_data/Values.tsv')[1:]}
template=P('code/manuscript.template').read_text()
refs=table('Reference_index.tsv')[1:]
def render(s):
 return re.sub(r'@(\w+)',lambda m:metrics[m[1]][0],s)
def tabmd(t):
 return '\n'.join('| '+' | '.join(x)+' |' for x in [t[0],['---']*len(t[0]),*t[1:]])
def blocks():
 for part in template.strip().split('\n\n'):
  if part.startswith('%TABLE'):
   j=part[6];yield 'table',table('tables/Table_'+j+'.tsv'),j
  elif part.startswith('%FIG'):yield 'fig','figures/Fig'+part[4:-1],part[4:-1]
  elif part=='%REFERENCES%':
   for j,citation,url,*etc in refs:yield 'ref',j+'. '+citation+' '+url,j
  elif part.startswith('#'):yield 'h'+str(part.split()[0].count('#')),render(part.split(' ',1)[1]),part
  else:yield 'p',render(part),part
def picture(x):
 data=base64.b64encode(P(x+'.svg').read_bytes()).decode()
 return '<img alt="'+x.split('/')[-1]+'" src="data:image/svg+xml;base64,'+data+'">'
def ht(t):
 return '<div class="scroll"><table>'+''.join('<tr>'+''.join('<'+k+'>'+html.escape(c)+'</'+k+'>' for c in row)+'</tr>' for i,row in enumerate(t) for k in ['th' if i==0 else 'td'])+'</table></div>'
def page(name,body,title):
 css=P('code/style.css').read_text()
 P(name+'.html').write_text('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+title+'</title><style>'+css+'</style></head><body><main>'+body+'</main></body></html>')
if __name__=='__main__':
 path='Manuscript_v0.6'
 doc=docx.Document();section=doc.sections[0];section.page_width=Inches(8.5);section.page_height=Inches(11)
 for field in ['left_margin','right_margin','top_margin','bottom_margin']:setattr(section,field,Inches(1))
 for s,sz in [('Normal',12),('Title',18),('Heading 1',15),('Heading 2',13)]:
  st=doc.styles[s];st.font.name='Times New Roman';st.font.size=Pt(sz);st.font.color.rgb=RGBColor.from_string('000000')
  if s!='Normal':st.font.bold=True
  for f in st.element.xpath('.//w:rFonts'):
   for att in list(f.attrib):
    if att.endswith('Theme'):del f.attrib[att]
  for l in st.element.xpath('.//w:pBdr'):l.getparent().remove(l)
  pf=st.paragraph_format;pf.space_before=Pt(0 if s=='Normal' else 10);pf.space_after=Pt(6);pf.line_spacing=1.1;pf.widow_control=True
 fp=section.footer.paragraphs[0];fp.alignment=2;fld=E('w:fldSimple');fld.set(qn('w:instr'),'PAGE');fp._p.append(fld)
 ledger=[];md=[];web=[];where='';prev=''
 for index,(k,v,orig) in enumerate(blocks()):
  src='';line='';el=''
  if k=='table':
   src='tables/Table_'+orig+'.tsv';line=tabmd(v);el=ht(v)
   t=doc.add_table(rows=len(v),cols=len(v[0]));t.autofit=False
   parts=([.095,.16,.11,.11,.26,.265] if orig=='4' else [1/len(v[0])]*len(v[0]))
   for j,w in enumerate(parts):t.columns[j].width=Inches(6.5*w)
   for i,row in enumerate(v):
    for j,word in enumerate(row):
     cell=t.cell(i,j);cell.width=Inches(6.5*parts[j]);p=cell.paragraphs[0];p.paragraph_format.space_after=Pt(3);p.paragraph_format.space_before=Pt(3);p.paragraph_format.keep_with_next=True
     run=p.add_run(word);run.font.size=Pt(9.5);run.bold=(i==0)
     if i==0:
      sh=E('w:shd');sh.set(qn('w:fill'),'DAE8EE');cell._tc.get_or_add_tcPr().append(sh)
  elif k=='fig':
   src='source_data/Figure_files.tsv';line='![Fig. '+orig+']('+v+'.png)';el=picture(v)
   p=doc.add_paragraph();p.alignment=1;p.paragraph_format.keep_with_next=True
   p.add_run().add_picture(v+'.png',width=Inches(6.18 if orig=='4' else 6.46))
  else:
   keys=re.findall(r'@(\w+)',orig)
   src='Reference_index.tsv' if k=='ref' else ' | '.join(x+'='+metrics[x][0]+' ('+metrics[x][1]+')' for x in keys)
   if k.startswith('h'):
    if k=='h2':where=v
    p=doc.add_paragraph(style={'h1':'Title','h2':'Heading 1','h3':'Heading 2'}[k]);p.paragraph_format.keep_with_next=True
    p.paragraph_format.page_break_before=(k=='h2' and where in ['Methods','Tables','Figure legends','Supplementary figures']) or (k=='h3' and (v.startswith('Fig.') or v.startswith('Supplementary Fig.')) and prev!='h2') or (k=='h3' and v.startswith('Table 3.'))
    line='#'*int(k[1])+' '+v;p.add_run(v)
   else:
    line=v;p=doc.add_paragraph();run=p.add_run(v)
    if k=='ref' or prev in ['fig','table']:run.font.size=Pt(10.5);p.paragraph_format.keep_together=True
   tag='p' if k=='ref' else k
   tx=html.escape(v)
   if k=='ref':
    u=v.split(' ')[-1];tx=tx.replace(u,'<a href="'+u+'">'+u+'</a>')
   el='<'+tag+'>'+tx+'</'+tag+'>'
  md.append(line);web.append(el)
  for mt in re.finditer(r'(?<![a-zA-Z])[−+\-]?\d[\d,]*(?:\.\d+)?(?:e[+-]?\d+)?%?|(?:[A-Za-z]+)\d+[a-zA-Z0-9]*',line):
   ledger.append([index,k,where,mt.start(),mt[0],src or 'Model or region identifier in Design.tsv'])
  prev=k
 out='\n\n'.join(md)+'\n';P(path+'.md').write_text(out);page(path,''.join(web),md[0][2:])
 doc.core_properties.title=md[0][2:];doc.core_properties.author='';doc.save(path+'.docx')
 with open('Claim_sources.tsv','w') as o:
  w=csv.writer(o,delimiter='\t');w.writerow(['block','type','section','offset','token','source_and_bindings']);w.writerows(ledger)
 print(len(ledger),'entries',len(md[2].split()),'abstract words')

