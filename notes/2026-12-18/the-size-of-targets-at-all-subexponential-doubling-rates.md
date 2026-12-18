# The size of targets at all subexponential doubling rates

Let $p$ be prime, $j\le\lceil\log_2 p\rceil$, and let $x$ have order at least $j$ modulo $p$. Form $W=\sum_{i=0}^{j-1} B_i x^i$ with independent fair bits. Write $h_D$ for the least log Mahler measure of a nontorsion algebraic unit of degree at most $D=\lfloor j/2\rfloor$ and $h$ for the infimum without a degree bound.

For a nonempty $A\subseteq\mathbb F_p$ put $K=|A+A|/|A|$ and $\rho=\Pr(W\in A)>0$. For all sufficiently large $j$,
~~~math
   \frac{\ln|A|}j\ge h_D-Cu\ln(2/u),
       \qquad u=\frac{\ln K+\ln(1/\rho)}j\le\frac12,                   \tag{1}
~~~
with an absolute $C$ and the continuous value at zero. In particular **any** $\ln K+\ln(1/\rho)=o(j)$ gives $\ln|A|\ge jh_D-o(j)$ uniformly at every prime. This removes the logarithmic restrictions on the doubling and hit rates in the [earlier target theorem](the-exact-binary-target-rate-at-nearly-exponential-doubling.md). The argument also works for a conditional sample of the middle layer or any other family of masks of subexponential relative cost.

## A short proof using entropy gain

Use Shannon entropy $H$ with natural logarithms. Allow any law on the $j$ bits, including dependence, with deficit $d=j\ln2-H(B_0,\ldots,B_{j-1})$. Call the resulting sum $X$ and keep $W$ for the original fair sum. Let $Y$ be any independent field-valued noise, and put $g=H(Y+X)-H(Y)$. Then for each integer $R\ge2$,
~~~math
             H(Y)\ge jh_D-Cj e^{-cR}-R(d+g).                             \tag{2}
~~~

Indeed write $V_R$ for a sum of $R$ independent copies of $X$, and $\mu_R$ for the corresponding law using $W$. The relative entropy of the input from fair independent bits is exactly $d$. By additivity on independent copies and data processing,
~~~math
   Rd\ge D_{\rm KL}(\mathcal L(V_R)\Vert\mu_R)
       =-H(V_R)+\mathbb E[-\ln\mu_R(V_R)]
       \ge-H(V_R)-\ln\|\mu_R\|_\infty .
~~~
Fourier inversion and the [absolute Fourier moment bound (7)](one-step-returns-to-arbitrary-sets-for-ordinary-binary-subset-sums.md#an-exponential-error-for-the-fourier-moment-at-every-width) give $`-\ln\|\mu_R\|_\infty\ge jh_D-Cj e^{-cR}`$. In that bound $jh_D$ is the least of the three terms because $h_D<1/5$, $\ln p\ge(j-1)\ln2$ and the order is at least $j$.

Now $H(V_R)\le H(Y+V_R)\le H(Y)+Rg$. The first inequality follows by conditioning on $Y$. For the second, each successive entropy gain is the mutual information between the new independent summand and the new total. Adding the preceding independent summands to $Y+X$ cannot increase that mutual information. This proves (2).

Condition the fair bits on $W\in A$, giving $d=\ln(1/\rho)$. Choose $Y$ uniform on $A$. Then $Y+X$ is supported on $A+A$ and $g\le\ln K$. Choose $R=\max(2,\lceil c^{-1}\ln(1/u)\rceil)$ for $u>0$, or take $R$ to infinity at zero. This proves (1). More generally if the bit law has deficit $d_0$ and gives a hit probability $\eta$ on $A$, its fair hit probability satisfies
~~~math
              \ln(1/\rho)\le\frac{d_0+H_{\rm bin}(\eta)}{\eta}
                          \qquad(\eta>0),
~~~
by data processing to the hit indicator, with $H_{\rm bin}$ binary entropy. For the uniform law on a family of fair mass $\beta$ the simpler $\rho\ge\beta\eta$ also holds.

## Exact limiting constants

Fix any set of relative natural density one among primes. In the dyad $2^{j-1}<p<2^j$ minimize $\ln |A|/j$ over primes in this set, over $\sqrt p<\mathop{\rm ord}_p(x)\le(p-1)/2$, and over targets with $K\le K_j$ and $\rho\ge\rho_j$. If
~~~math
           K_j\to\infty,\qquad 0<\rho_j\le1,\qquad
                 \ln K_j+\ln(1/\rho_j)=o(j),
~~~
then the minimum tends to $h$. One can also enlarge the order range to all orders at least $j$. Equation (1) gives the lower limits. For the upper limits take any fixed nontorsion unit of degree $a$ and log measure $H_0<1/5$. A positive proportion of primes in each sufficiently late dyad have a reduction in the stated interval. At this reduction the image of a lattice box contains **all** the endpoints with doubling at most $5^a$ and size at most $\exp(jH_0+O_a(\ln j))$. Let $H_0$ approach $h$. [Order interval](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) · [Lattice box](the-exact-rate-of-small-doubling-targets-for-ordinary-prime-field-words.md#matching-upper-bound-at-every-sufficiently-large-width)

The same limit holds if one minimizes $H(Y)/j$ under $g\le\eta_j$ for any prescribed $0<\eta_j\le1/2$ with $\ln(1/\eta_j)=o(j)$, and any specified bit law at each $p,x$ of uniformly sublinear deficit. For the lower bound let $R$ grow slowly enough that $R(d+\eta_j)=o(j)$ in (2). For the upper bound at the fixed reduction take $S$ to be the unrestricted binary support and $A_i=i(S-S)$ for $0\le i\le L=\lceil j^2/\eta_j\rceil$, starting at the singleton zero. The same packing bound gives $\ln|A_L|\le jH_0+O_a(\ln(2jL))=jH_0+o(j)$. By telescoping some $i<L$ satisfies $\ln(|A_{i+1}|/|A_i|)\le\eta_j$. For $Y$ uniform on $A_i$, the support of $Y+X$ is inside $A_{i+1}$ because $0\in S$. This choice works simultaneously for all bit laws.

Finally let $K(L)\to\infty$ with $\ln K(L)=o(\ln L)$. Over all primes and multipliers of order at least $n=\lceil\log_2p\rceil$ and sets with $|A|\le L$, $|A+A|\le K(L)|A|$, one has
~~~math
         \lim_{L\to\infty}\frac1{\ln L}
          \sup_{p,x,A}\sum_{j=1}^n\Pr(W_j(x)\in A)=\frac1h ,
~~~
where $W_j$ is the fair prefix and $1/0=+\infty$. For the lower bound use the same fixed-unit construction at width $n=\lfloor(1-\epsilon)\ln L/H_0\rfloor$. Its box contains all shorter endpoints by zero padding, so the sum is $n$. Let $\epsilon$ decrease to zero and $H_0$ decrease to $h$. For $h>0$ and any $a>1/h$, a hit probability at least $j^{-2}$ at $j\ge a\ln L$ would give $\ln|A|/j\ge h-o(1)$ by (1), contradicting $\ln|A|/j\le1/a$. Summing the remaining tail proves the upper bound. The positivity of $h$ remains open.
