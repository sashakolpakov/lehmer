# How many breaks in consecutive powers can remove the diameter contraction?

Let $m=\lceil\log_2 p\rceil=2s$, $Q=\ln p$ and $L=(\ln m)^4$. Fix any integer sequence $r\to\infty$ with $r\le\ln m$. At every sufficiently large prime of this width there is a primitive root $x$ and a set $J$ of $s$ power indices, disjoint modulo $p-1$ from $J+s$, with the following properties. Write $z=x^s$, let $S(J)$ be the ordinary subset sums on $`\{x^e:e\in J\}`$, put $A=S(J)-S(J)$, and let $D,D'$ be the prime-cycle diameters with step sets $A,A+zA$. Then
```math
     \ln D=L+O(\ln m),\qquad
     \ln D'=\frac{r}{r+1}L+O(\ln m),\qquad
     \ln|S(J\cup(J+s))|\ll\frac{m}{(\ln m)^3}.                         \tag{1}
```
The index set $J$ is a union of at most $(1+o(1))rL/(2\ln2)$ consecutive runs, so all but $O(rL)$ of the successive ratios of jumps can equal $x$. The full set of $m$ distinct jumps has multiplicative doubling bounded by an absolute constant. At the very same multiplier the ordinary sums on the genuine consecutive list of $m$ powers occupy at least $p/m^{10}$ residues. Also for $1\le k\le m$, every nonzero integer polynomial of degree at most $k$ vanishing at $z\bmod p$ has coefficient one-norm at least $p^{1/(k+1)}/m^{11}$.

The base-two word length, the actual shift $x^s$, large multiplicative order, bounded multiplicative doubling and a proportion tending to one of genuine adjacent $x$ ratios can therefore coexist with subexponential ordinary support and $\ln D'/\ln D\to1$. The factor $r$ in the number of runs can tend to infinity arbitrarily slowly. This strengthens the example with an unrestricted choice of first-block indices. [Construction without the run-count constraint](what-fails-when-the-first-binary-block-no-longer-uses-consecutive-powers.md)

## Boxes on fixed exponent sets

Take a fixed set $E$ of $n\ge2$ distinct nonnegative exponents, with maximum at most $O(m\ln m)$. For $x\ne0$, let $G_E(x)$ be the signed-digit box on these exponents, with each digit independently zero, one or minus one. Its diameter satisfies
```math
        Q/n-O(1)\le \ln\Delta(G_E(x))\le Q/n+O(\ln m)                  \tag{2}
```
outside $O(p/m^9)$ field elements, with absolute constants for the exponents used below. The lower bound counts all vectors of integers in a box of radius equal to the diameter. For the upper bound take uniform independent digits from zero through $b-1$, where $b=\lceil p^{1/n}\rceil$. Distinct digit vectors differ by a polynomial nonzero modulo $p$ since $b-1<p$. It vanishes at most $O(m\ln m)$ times. Averaging collision probabilities over $x$, and including equal vectors with probability $b^{-n}\le1/p$, gives a mean $O(m\ln m/p)$. Outside the indicated exceptional set the collision probability is $O(m^{10}\ln m/p)$. Cauchy–Schwarz bounds the support from below by its reciprocal. By Cauchy–Davenport at most $O(m^{10}\ln m)$ copies fill the field. Their signed digit cap is at most this multiple of $b$. This proves (2).

Use the same argument on the genuine consecutive binary list of width $m$, where the equal-word probability is $2^{-m}<1/p$ and each nonzero difference polynomial has at most $m-1$ roots. All but $O(p/m^9)$ multipliers give support at least $p/m^{10}$. The relation-height test at $z$ also excludes $o(p/m^3)$ choices of $x$: sum $k(3p^{1/(k+1)}/m^{11})^{k+1}$ over the degrees with threshold at least one and take at most $s$ preimages of every bad $z$. The later applications of (2) use only $s+2$ predetermined exponent sets, so they hold together outside $o(p/m^3)$ multipliers. In particular a proportion tending to one among the primitive roots satisfy all tests, using $\varphi(p-1)/(p-1)\ge1/(1+\log_2p)$.

## Placing whole consecutive runs

Put $h=\lfloor Q/(rL)\rfloor$, $N=\lfloor s/h\rfloor$, $u=s-Nh$, and $t=\lfloor(s/(rh))^{1/4}\rfloor$. For $0\le i<r$ allocate $`N_i\in\{\lfloor N/r\rfloor,\lceil N/r\rceil\}`$ with $\sum N_i=N$. At index $i$ select $N_i$ distinct coefficients $c$ and install a separate full run
```math
                            c z^i,\;c z^i x,\;\ldots,\;c z^i x^{h-1}
```
for each. If $u>0$, install one further run of length $u$ in the first column using a fresh coefficient. There are now exactly $s$ sites.

The even columns draw from $`C=\{2^a3^b5^c7^e:0\le a,b,c,e<t+2\}`$, always including $1$ among the full runs. The odd columns draw from $`11C\cup\{37,38\}`$, always including both $37$ and $38$ among the full runs. These palettes are disjoint. There is room in both since $N_i\le(t+1)^4$ and $|C|=(t+2)^4$ by prime factorization. Each $N_i$ tends to infinity. All coefficients are positive integers of size $m^{O(1)}$, since $t=O(\ln m)$. Each column uses $O(L)$ of them.

In the doubled list each prescribed residue has the form $c x^{is+j}$ with $0\le i\le r$ and $0\le j<h<s$. At a fixed exponent the coefficients are distinct by construction and the disjointness of adjacent palettes. Across distinct exponents, a coincidence is a root of a nonzero binomial modulo $p$ of degree at most $rs+h$. Over all $O(m^2)$ pairs this excludes only polynomially many $x$. Select a primitive root satisfying (2), the genuine-word and relation tests, and this extra condition. Its discrete logarithms give an index set $J$ with $J\cap(J+s)=\varnothing$. Each full or partial run is an interval in the cyclic exponent group. A cyclic listing can merge adjacent intervals without increasing the claimed number of runs. The number installed is at most $N+1\sim rL/(2\ln2)$.

For $a=r,r+1$, define $`E_a=\{is+j:0\le i<a,\ 0\le j<h\}`$. At every exponent of $E_r$, signed digits in $[-1,1]$ can be realized separately, using the coefficient $1$ or the difference $38-37$. Formal input choices for different exponents are disjoint. The largest resulting digit is bounded by the coefficient sum in its column, at most $T=m^{O(1)}$. Thus
```math
           G_{E_r}(x)\subseteq A\subseteq T G_{E_r}(x),\qquad
           G_{E_{r+1}}(x)\subseteq A+zA\subseteq 2T G_{E_{r+1}}(x).
```
For the second lower inclusion use the first block in the first $r$ columns and the shifted last column in column $r$. Apply (2) with $n=rh,(r+1)h$. Multiplying the digit cap by $2T$ can reduce the log diameter by at most $\ln(2T)+O(1)$. Since $Q/(rh)=L+O(rL^2/Q)=L+o(1)$, the two diameter estimates in (1) follow. The full ordinary endpoints lie in a box of at most $(2T+1)^{(r+1)h}$ integer vectors, proving the support estimate.

To verify multiplicative doubling, every jump of either block lies in $`(C\cup11C\cup\{37,38\})\{x^j z^i:0\le j<h,0\le i\le r\}`$. The product of two palettes has $O((t+2)^4)=O(L)$ elements: $CC$ has at most $(2t+3)^4$ and the other pieces are a fixed number of translates of $CC$, $C$ or singletons under multiplication. Products of the exponent parts have $O(rh)$ possibilities. The full product set thus has $O(Lrh)=O(m)$ elements, and the jump set has exactly $m$.

## An unavoidable number of breaks

The same good multipliers satisfy an estimate for *every* first half formed from $B$ nonempty runs with adjacent ratio $x$, even if the runs are chosen after inspecting $x$. For every $1\le w\le s$ apply (2) to $E(w)=[0,w)\cup[s,s+w)$ with integer indices. Simultaneity was included in the exceptional count above. A longest first-block run has length $w\ge s/B$ and its copy in the second block is multiplied by $x^s$. The doubled step set contains a nonzero scalar multiple of $G_{E(w)}(x)$. Consequently
```math
                         \ln D'\le B\frac{\ln p}{2s}+O(\ln m).
```
If $\ln D'\sim L$, this forces at least $(1-o(1))L/\ln2$ runs since $2s=m$ and $\ln p/m\to\ln2$. Thus $o(L)$ breaks cannot yield the large doubled diameter here. The construction attains this scale within an arbitrarily slowly diverging factor. Whether the original consecutive first block always supplies a fixed power decrease remains open.
