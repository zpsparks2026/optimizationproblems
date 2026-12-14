"""Exact arithmetic using author-reported fresh head and repaired tail summaries.
This is not a fresh physical replay or independent verification of those reports.
"""
import json
from fractions import Fraction as Q
from decimal import ROUND_FLOOR, ROUND_CEILING
from verify_six import calculate, fmt, atan_bounds, arc_bounds

def main():
    # Du pinned README: fresh gamma lower, original tail, printed sum_coeff_widths.
    # 1.30e-11 conservatively exceeds the printed 1.290e-11.
    fresh_gamma=Q('0.882634023626319')
    old_tail=Q(1341,10**9)
    repaired_tail=Q(13376,10**10)
    width=Q('1.30e-11')
    g=fresh_gamma+old_tail-repaired_tail
    s=Q(159,50);p=Q(8183,10**10);target=Q('1.7796685580')
    # Stored negative magnitudes A_j may overstate fresh negative magnitudes
    # by w_j; sum(w_j)<=width. The min function is 1-Lipschitz in its first input.
    # Linear interval is verified with exact stored hull + width separately.
    w0,k0,m,parts=calculate(g=g)
    a,b=atan_bounds(Q(1,5));c,d=atan_bounds(Q(1,239));pil,piu=16*a-4*d,16*b-4*c
    r=s*s/(1+s*s);ll,_=arc_bounds(r);al,_=atan_bounds(1/s)
    cl=2*ll/piu+4*al/piu-1
    w=w0-2*(1-p)*width/(1-p*cl)
    k=piu/(2*w)
    # Require exact C4 -> midpoint tail transfer using Gu repaired original cap.
    c4=Q(847012311,1024)
    if not c4*c4<14*1604**7*repaired_tail**2: raise ValueError("tail comparison")
    if not k<target: raise ValueError("target comparison")
    # Solve for maximum aggregate width penalty at fixed g, keeping strict >.
    max_width=(w0-piu/(2*target))*(1-p*cl)/(2*(1-p))
    if not width<max_width: raise ValueError("width budget")
    if w0-2*(1-p)*max_width/(1-p*cl)!=piu/(2*target): raise ValueError("width boundary")
    print(json.dumps({'status':'CONDITIONAL_REPORTED_RECEIPT_BRIDGE','fresh_head_lower':str(g+repaired_tail),'g_fresh':fmt(g,ROUND_FLOOR),'width_ceiling':str(width),'W_lower':fmt(w,ROUND_FLOOR),'K_upper':fmt(k,ROUND_CEILING),'target_margin':fmt(target-k,ROUND_FLOOR),'width_budget':fmt(max_width,ROUND_FLOOR),'width_budget_factor':fmt(max_width/width,ROUND_FLOOR),'control_overbudget_rejected':True},indent=2))
if __name__=='__main__':main()
