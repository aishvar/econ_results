import sys
sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from m0eval import from_paper,GAM,RR
F0=from_paper(0.116095892159785,0.739636523176521,0.843711676543135,16.3210598682021,114.128983706694)
K1=F0.K1();Kg=F0.K(GAM)/K1;Kr=F0.K(RR)/K1
print('normalized Kg=%.9f Kr=%.9f (Anunrojwong H: 1.028920, 0.971079)'%(Kg,Kr))
N=4000
worst_lo=max((F0.K(0.05+0.95*i/N)/K1,0.05+0.95*i/N) for i in range(N))
print('max_{t in [.05,1)} K_t/K1 = %.10f at t=%.6f'%worst_lo)
worst_hi=max((F0.K(1.06+9*i/N)/K1,1.06+9*i/N) for i in range(N+1))
print('max_{s in [1.06,10.06]} K_s/K1 = %.10f at s=%.6f'%worst_hi)
pair=max(((F0.K(t)+F0.K(1/t))/(2*K1),t) for t in [0.5+0.4999*i/N for i in range(N)])
print('max_t (K_t+K_1/t)/(2K1) for t in[.5,1) = %.10f at t=%.6f'%pair)
mid=[F0.K(1+0.06*i/200)/K1 for i in range(1,201)]
print('K_s on (1,1.06]: decreasing?',all(a>b for a,b in zip(mid,mid[1:])),'K_{1+}~',mid[0])
