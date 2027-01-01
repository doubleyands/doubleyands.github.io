"""Theorem 1 of DeepONet as tiles, one tile per number (m = 5, n = 4, p = 3).

Writes a draw.io file: python tiles.py en out.drawio (or ko)
Export: draw.io -x -f png -s 2.4 -b 15 -o out.png out.drawio
"""
import sys
import xml.etree.ElementTree as ET
m,nn,p,t=5,4,3,16
KO=sys.argv[1]=="ko"
L=(lambda en,ko:ko) if KO else (lambda en,ko:en)
# (normal, highlighted)
W=("#F6C896","#E8791E"); IN=("#2F80ED","#2F80ED"); H=("#A9DDBD","#1F9254"); BB=("#7B4FE0","#7B4FE0"); TT=("#12A5A5","#12A5A5"); GG=("#E0405A","#E0405A")
FF="fontFamily="+L("Segoe UI","Malgun Gothic")+";fontColor=#1D1D1F;"
mx=ET.Element("mxfile"); dg=ET.SubElement(mx,"diagram",name="tiles")
gm=ET.SubElement(dg,"mxGraphModel",grid="0",page="1",pageWidth="800",pageHeight="900",math="1"); root=ET.SubElement(gm,"root")
ET.SubElement(root,"mxCell",id="0"); ET.SubElement(root,"mxCell",id="1",parent="0"); n=[1]; count={}
def cell(v,x,y,w,h,st):
    n[0]+=1; c=ET.SubElement(root,"mxCell",id=f"c{n[0]}",value=v,style=st+FF,vertex="1",parent="1")
    ET.SubElement(c,"mxGeometry",{"x":str(x),"y":str(y),"width":str(w),"height":str(h),"as":"geometry"})
def text(v,cx,cy,w,h=20,fs=14,b=0,al="center"):
    cell(v,cx-w/2 if al=="center" else cx,cy-h/2,w,h,f"text;html=1;whiteSpace=wrap;align={al};verticalAlign=middle;spacing=0;fontSize={fs};fontStyle={b};")
IC=dict(i="#1F9254",j="#1D66D6",k="#7B4FE0")
def Q(s):                                     # @i -> coloured index
    for a,c in IC.items(): s=s.replace("@"+a,f"\\color{{{c}}}{{{a}}}")
    return s
M=lambda s:f"\\({Q(s)}\\)"
def tick(v,cx,cy,a,big=False): text(f'<font color="{IC[a]}"><b>{"<i>"+v+"</i>" if big else v}</b></font>',cx,cy,16,16,17 if big else 12.5)
def ix(a,v): return f"\\color{{{IC[a]}}}{{{v}}}"
def grid(name,x,cy,r,c,col,lab,dim="",hot=lambda i,j:False,v="",h=""):   # v/h: index letter on the vertical/horizontal axis
    count[name]=count.get(name,0)+r*c
    top=cy-r*t/2
    if v:
        x+=28; tick(v,x-21,cy,v,True)
        for i in range(r): tick(str(i+1),x-8,top+i*t+t/2,v)
    if h:
        tick(h,x+c*t/2,top-27,h,True)
        for j in range(c): tick(str(j+1),x+j*t+t/2,top-8,h)
    for i in range(r):
        for j in range(c): cell("",x+j*t,top+i*t,t,t,f"rounded=1;html=1;fillColor={col[1] if hot(i,j) else col[0]};strokeColor=#ffffff;strokeWidth=1.5;")
    text(M(lab),x+c*t/2,top-(48 if h else 13),70,18,15)
    if dim: text(dim,x+c*t/2,cy+r*t/2+12,70,18,14)
    return x+c*t
def op(s,x,cy,w=26,fs=17): text(M(s),x+w/2,cy,w,24,fs); return x+w
def rule(y): cell("",20,y,820,1,"line;html=1;strokeColor=#D2D2D7;strokeWidth=1;")
def arrow(x1,x2,y):
    n[0]+=1; c=ET.SubElement(root,"mxCell",id=f"c{n[0]}",style="html=1;endArrow=classic;strokeColor=#1D1D1F;",edge="1",parent="1")
    g=ET.SubElement(c,"mxGeometry",{"relative":"1","as":"geometry"})
    for a,q in (("sourcePoint",x1),("targetPoint",x2)): ET.SubElement(g,"mxPoint",{"x":str(q),"y":str(y),"as":a})
R=840
text(M(r"G(u)(y)\;\approx\;\sum\limits_{@k=1}^{3}\;\underbrace{\sum\limits_{@i=1}^{4} c_{@i}^{@k}\;\underbrace{\sigma\Big(\sum\limits_{@j=1}^{5}\xi_{@i@j}^{@k}\,u(x_{@j})+\theta_{@i}^{@k}\Big)}_{h_{@i}^{@k}}}_{B_{@k}}\;\;\underbrace{\sigma\big(w_{@k}\,y+\zeta_{@k}\big)}_{T_{@k}}"),R/2+10,58,R,90,18)
for x,a,d in ((90,"j",L("sensor, 1 to 5","sensor 번호, 1 ~ 5")),(330,"i",L("hidden neuron, 1 to 4","은닉 뉴런 번호, 1 ~ 4")),(585,"k",L("branch–trunk pair, 1 to 3","branch·trunk 쌍 번호, 1 ~ 3"))):
    tick(a,x,136,a,True); text(d,x+14,136,220,20,15,al="left")
rule(158)
AX,BX=90,560
text("① &nbsp;"+M(r"h_{@i}^{@k}=\sigma\Big(\sum_{@j}\xi_{@i@j}^{@k}\,u(x_{@j})+\theta_{@i}^{@k}\Big)"),AX+170,188,360,34,16)
text(L("Fix i, then multiply and add along j (dark row: i = 1)","i를 하나 정하고, j를 따라 곱해서 더한다 (진한 줄은 i = 1)"),AX+170,218,420,20,14.5)
text("② &nbsp;"+M(r"B_{@k}=\sum_{@i} c_{@i}^{@k}\,h_{@i}^{@k}"),BX+120,188,260,34,16)
text(L("Multiply and add along i","i를 따라 곱해서 더한다"),BX+120,218,260,20,14.5)
allhot=lambda i,j:True
for q in range(p):
    cy=320+q*146; K=ix("k",q+1); last=q==p-1; d=lambda s:s if last else ""
    text(f'<font color="{IC["k"]}"><i>k</i> = {q+1}</font>',46,cy,56,20,16,1)
    first=lambda i,j:i==0
    x=op(r"\sigma\big(",AX,cy,30)
    x=grid("xi",x,cy,nn,m,W,rf"\xi^{{{K}}}",d("4 × 5"),first,"i","j"); x=op(r"\times",x+4,cy,20)
    x=grid("u",x,cy,m,1,IN,"u",d("5 × 1"),v="j"); x=op("+",x+6,cy,20)
    x=grid("theta",x,cy,nn,1,W,rf"\theta^{{{K}}}",d("4 × 1"),first,"i"); x=op(r"\big)",x,cy,12); x=op("=",x,cy,22)
    x=grid("h",x,cy,nn,1,H,rf"h^{{{K}}}",d("4 × 1"),first,"i")
    arrow(x+14,BX-12,cy)
    x=grid("c",BX,cy,1,nn,W,rf"c^{{{K}}}",d("1 × 4"),allhot,h="i"); x=op(r"\times",x+4,cy,20)
    x=grid("h",x,cy,nn,1,H,rf"h^{{{K}}}",d("4 × 1"),allhot,"i"); x=op("=",x+6,cy,24)
    grid("B",x+8,cy,1,1,BB,rf"B_{{{K}}}",d("1 × 1"))
rule(706)
cy=842
text("③ &nbsp;"+M(r"T_{@k}=\sigma\big(w_{@k}\,y+\zeta_{@k}\big)"),AX+170,736,330,30,16)
text(L("One value for each k (no Σ)","k마다 한 칸씩 계산한다 (Σ 없음)"),AX+170,764,330,20,14.5)
x=op(r"\sigma\big(",AX+20,cy,30); x=grid("w",x,cy,p,1,W,"w","3 × 1",allhot,"k"); x=op(r"\times",x+4,cy,24)
x=grid("y",x+4,cy,1,1,IN,"y","1 × 1"); x=op("+",x+6,cy,24); x=grid("zeta",x,cy,p,1,W,r"\zeta","3 × 1",allhot,"k"); x=op(r"\big)",x,cy,12); x=op("=",x,cy,24)
x=grid("T",x,cy,p,1,TT,"T","3 × 1",v="k"); arrow(x+14,BX-12,cy)
text("④ &nbsp;"+M(r"G(u)(y)\approx\sum_{@k} B_{@k}\,T_{@k}"),BX+120,736,270,30,16)
text(L("Multiply and add along k","k를 따라 곱해서 더한다"),BX+120,764,260,20,14.5)
x=grid("B",BX+8,cy,1,p,BB,"B","1 × 3",h="k"); x=op(r"\times",x+4,cy,20); x=grid("T",x,cy,p,1,TT,"T","3 × 1",v="k"); x=op(r"\approx",x+6,cy,24); grid("G",x+20,cy,1,1,GG,"G(u)(y)","1 × 1")
rule(912)
for x,col,s,w in ((60,W[1],L("learned (ξ, θ, c, w, ζ)","학습하는 숫자 (ξ, θ, c, w, ζ)"),210),(300,IN[1],L("input (u, y)","입력 (u, y)"),80),(430,H[1],L("hidden h","은닉층 h"),80),(560,BB[1],L("branch B","branch 출력 B"),115),(700,TT[1],L("trunk T","trunk 출력 T"),115)):
    cell("",x,926,t,t,f"rounded=1;html=1;fillColor={col};strokeColor=#ffffff;"); text(s,x+22,934,w,20,14.5,al="left")
print(count); assert (count["xi"],count["theta"],count["c"],count["w"],count["zeta"])==(p*nn*m,p*nn,p*nn,p,p)
ET.ElementTree(mx).write(sys.argv[2],encoding="utf-8",xml_declaration=True)
