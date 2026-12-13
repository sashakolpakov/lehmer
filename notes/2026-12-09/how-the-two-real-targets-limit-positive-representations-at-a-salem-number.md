# How the two real targets limit positive representations at a Salem number

Let \(\alpha=e^h>1\) have the real conjugate \(e^{-h}\), and let \(R_b(y)\) count representations of \(y>0\) by \(b\ge1\) distinct integer powers of \(\alpha\), all of them with positive sign. If the count is positive, the conjugate target \(y'>0\) is determined by \(y\). In particular specifying the second exact value does not split a fiber of the first. Its magnitude does constrain the size of that fiber. Put \(V(y)=\ln(yy')\); this quantity is invariant under shifting all exponents by the same integer.

For every fixed \(\lambda>0\), with an absolute-in-source constant \(C_\lambda\), for \(0<h\le1\) we have
\[
 R_b(y)\le
   \left(yy'e^{-h(b-1)}\right)^\lambda
   \left[\frac{1+C_\lambda h}{(1+\lambda)h}\right]^{b-1}.            \tag{1}
\]
The unweighted estimate is \(R_b(y)\le(1+1/h)^{b-1}\). These bounds hold also for any specified pair of real targets when counting words that attain both at the two positive real bases \(e^{\pm h}\), without algebraicity. [The unweighted finite estimate (6)](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#a-uniform-additive-error-for-positive-targets)

At a Salem number let \(M_b(r)=\sup_{V(y)\le rb}R_b(y)\), with zero for an empty class. For every fixed \(r>0\), along any sequence of Salem numbers with \(h\to0\), both the lower and upper limits in \(b\) satisfy
\[
 \lim_{h\to0}h\liminf_{b\to\infty} M_b(r)^{1/b}
 =\lim_{h\to0}h\limsup_{b\to\infty} M_b(r)^{1/b}
 =\begin{cases}r e^{1-r},&0<r<1,\\ 1,&r\ge1.\end{cases}             \tag{2}
\]
In particular the scale \(V(y)\sim b\) is the smallest at which the unrestricted positive growth constant \((1+o(1))/h\) can be reached in these successive limits. Existence of Salem numbers tending to one is open. Estimate (1) is unconditional at every indicated pair of real bases.

## Counting the gaps between consecutive digits

Set \(c=e^h\) and \(a=1+\lambda\). There exists a positive, nonincreasing function \(g\) on the real line, equal to one on \(({-}\infty,1]\), with
\[
 \int_{\max(1,x)}^\infty (1-1/v)^\lambda g(v-1)\frac{dv}{v}
             =\frac{g(x)}{1+\lambda}\qquad(x>0).                       \tag{3}
\]
To see this, take independent \(U_i\) on \((0,1)\) of density \(a u^{a-1}\), and \(X=\sum_{l\ge1}U_1\cdots U_l\). Its expectation is \(a\), so it is finite almost surely. It is unbounded in support, by taking an arbitrarily long initial run of \(U_i\) sufficiently close to one. In law \(X=U_1(1+X')\) with \(X'\) an independent copy. Conditional on \(X'\) the density at \(x>0\) is \(a x^\lambda(1+X')^{-a}{\bf1}_{x<1+X'}\). Thus the unconditional density has the form \(C x^\lambda g(x)\), where \(g\) decreases, is positive everywhere, and equals one on \([0,1]\) by normalization. It is continuous since \(X'\) has a density. Now condition instead on \(U_1\) and insert the same density for \(X'\) in \(X=U_1(1+X')\). The change of variable \(v=x/U_1\) gives (3).

At a positive residual target \(y_0\) and cap \(C_0\) on the largest available digit, write \(x=y_0/C_0\). List a representation in decreasing order. Give each choice \(z\) the weight \((z/C_0)^\lambda\) and use next cap \(z/c\). Then \(v=y_0/z\) belongs to a geometric grid of ratio \(c\); a nonfinal choice requires \(v>1\), \(v\ge x\). At the next step the state is \(c(v-1)\). Use the potential \(f(x)=x^\lambda g(x/c)\).

Write \(U(w)=(1-1/w)_+^\lambda\) for \(w>0\). The individual weighted continuation potential divided by \(c^\lambda x^\lambda\) is \(U(v)g(v-1)\). On the log-cell \([v,cv]\) we have \(U(v)\le U(u)\), \(g(v-1)\le g(u/c-1)\). Sum over disjoint cells and substitute \(w=u/c\). The resulting bound for \(h\sum_v U(v)g(v-1)\) is
\[
        \int_{\max(1,x)/c}^\infty U(cw)g(w-1)\frac{dw}{w}
        \le \frac{1+O_\lambda(h)}{1+\lambda} g(x/c).                  \tag{4}
\]
Indeed with \(U(w)\) in place of \(U(cw)\) the integral is exactly (3) at \(x/c\), since \(U\) vanishes on \((0,1]\). For \(x/c\le2\), the excess is bounded by \(h\): for every increasing function from zero to one on the log-line, the integral of its increment under translation by \(h\) is exactly \(h\), by Fubini on its Stieltjes measure. Here \(g(w-1)\le1\) and \(g(x/c)\ge g(2)>0\). For \(x/c>2\), throughout the domain
\[
 \frac{U(cw)}{U(w)}=\left(1+\frac{1-1/c}{w-1}\right)^\lambda
                      \le1+O_\lambda(h).
\]
This proves (4). The factor \(c^\lambda=1+O_\lambda(h)\) is absorbed into the constant. At the last digit the weight of the only possible choice is \(x^\lambda\) if \(x\le1\), where \(g(x/c)=1\); otherwise there is no choice. Induction now bounds the total weight of all \(b\)-term representations by \(f(x)[(1+C_\lambda h)/((1+\lambda)h)]^{b-1}\).

Initially take cap \(C_0=y\), so \(x=1\) and \(f(x)=1\). If \(z_b\) is the last digit then the full product of all weights telescopes to \((c^{b-1}z_b/y)^\lambda\). The reciprocal sum has a positive contribution \(1/z_b\), so this product is at least \((c^{b-1}/(yy'))^\lambda\). This gives (1).

## Attaining the rate on the original sites

For fixed \(r<1\), optimize (1) at \(\lambda=1/r-1\); the factor \(e^{\lambda r}/(1+\lambda)\) equals \(r e^{1-r}\). For \(r\ge1\) use the unweighted bound. This gives the upper half of (2).

For the matching lower choose any \(0<r'<\min(r,1)\) and \(0<h<r'\). Take \(n=\lfloor r'b/h\rfloor\). Every \(b\)-subset of the first \(n\) powers gives a positive target satisfying
\[
              V(y)\le (n-1)h+2\ln\frac1{1-e^{-h}}\le rb
\]
for all sufficiently large \(b\) at fixed \(h\). The full list at a fixed Salem number has at most \(e^{nh}n^{O_\alpha(1)}\) endpoints. This follows by enclosing its archimedean images in geometric-series boxes and using the integral norm to separate order points, or the [native support bound](how-many-positive-and-negative-sites-a-slow-salem-relation-needs.md#positive-representations-and-reduction-at-a-prime). Thus some such target has at least \(\binom nb e^{-nh} n^{-O_\alpha(1)}\) representations, entirely within the indicated window. If \(\mathsf H(z)=-z\ln z-(1-z)\ln(1-z)\), Stirling yields
\[
       \liminf_{b\to\infty} M_b(r)^{1/b}
             \ge \exp\!\left[\frac{r'}{h}\mathsf H(h/r')-r'\right].
\]
Multiplying by \(h\), taking \(h\to0\) first at this fixed \(r'\), and then \(r'\uparrow\min(r,1)\) gives (2).

This lower bound also holds for the actual list on \(n=\lceil\log_2p\rceil\) sites at every degree-one prime reduction of any fixed Salem source with \(h<\ln2\), by taking \(b=\lfloor hn/r'\rfloor\) and letting \(p\to\infty\). All binary equalities lift by the norm bound \(n^d e^{(n-1)h}<p\), so the real pair and its representation count on this window are read from the measured endpoint. In particular primes with order above \(\sqrt p\) remain available on a positive lower proportion of every sufficiently large dyad, with the proportion depending on the fixed source. The constants or rate limits at moving sources require the orders of limits in (2). [High-order prime transfer and the finite-word hypotheses](which-primitive-templates-can-carry-the-required-growth-at-a-small-unit.md#removing-templates-supported-in-a-single-stride)

## An exact bound by weighting the occupied digits

There is a short proof of the profile using the [positive ordering recurrence (5)](two-prescribed-positive-targets-count-every-signing-on-a-skew-support.md#an-ordering-test-on-the-actual-prime-residues). It gives the following alternative finite estimate with no implicit constant, simultaneously at every \(h>0\) and \(\lambda\ge0\). Put \(D=(1-e^{-h})^{-1}\). Then
\[
              R_b(y)\le (yy')^\lambda
                           \left(\frac{D}{1+\lambda}\right)^{b-1}.      \tag{5}
\]
To prove it fix any lower bound \(t>0\) on the allowed digits, and count representations with all digits at least \(t\). The inductive bound at a positive target \(y\) is \((y/t)^\lambda[D/(1+\lambda)]^{b-1}\), also allowing further arbitrary site exclusions. For \(b=1\) an existing digit forces \(y\ge t\) and is uniquely determined. For \(b\ge2\) count each representation once by weighting each of its digits \(z\) by \(z/y\) and summing over its digits. After deleting the distinguished site the residual positive target is \(y-z\); ignoring the exclusion of \(z\) can only enlarge its dictionary. Thus each weighted inductive contribution, after removing the common factor \((y/t)^\lambda[D/(1+\lambda)]^{b-2}\), is at most \(u(1-u)^\lambda\), where \(u=z/y\in(0,1)\). The geometric intervals \([e^{-h}u,u]\) have disjoint interiors. On each interval \((1-x)^\lambda\ge(1-u)^\lambda\). Consequently
\[
    (1-e^{-h})\sum_{u}u(1-u)^\lambda\le\int_0^1(1-x)^\lambda dx
                                    =\frac1{1+\lambda}.
\]
This proves the induction. The reciprocal target puts every digit above or at \(t=1/y'\), giving (5). For \(b>1\) with positive count, set \(r=V(y)/(b-1)>0\); positivity implies \(yy'\ge b^2\) by Cauchy–Schwarz. Optimizing (5) directly yields \(R_b(y)\le[D r e^{1-r}]^{b-1}\) for \(r\le1\), and \(R_b(y)\le D^{b-1}\) otherwise. In particular the two ends of the positive Salem capacity interval \([(e^h-1)^{-1},D]\) differ by exactly one.
