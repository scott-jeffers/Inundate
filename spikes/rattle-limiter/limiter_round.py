# Search for cases where the explicit-outflow limiter's scaled outflows, summed in f64,
# exceed the water available (the property the limiter is meant to guarantee).
import random, math
random.seed(1)
trials=200000; bad=0; worst=0.0
for t in range(trials):
    n=random.randint(1,4)
    e=[random.uniform(0.01,10)*10**random.uniform(-3,3) for _ in range(n)]
    out=0.0
    for x in e: out+=x
    avail=out*random.uniform(0.01,0.999)
    f=avail/out
    s=0.0
    for x in e: s+=f*x
    if s>avail:
        bad+=1; worst=max(worst,(s-avail)/avail)
print(f"{bad}/{trials} cases: sum of limited outflows > available; worst relative excess {worst:.2e}")
