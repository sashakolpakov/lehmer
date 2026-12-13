# How consecutive powers improve the binary support certificate from a thin annulus

Let $n=\lceil\log_2p\rceil$ and let $x$ have order greater than $2n^2$ in $\mathbb F_p^\times$. Write $S=\ln|S_n(x)|$ for the log support of the first $n$ binary powers, and let $\Phi(h)=n^{-1}\sum_{i=0}^{n-1}e_p(hx^i)$. Fix $k\ge1$ and $0\le\sigma<1$. At any $k$ nonzero directions $u_j$ take radii $1/n\le r_j\le1/2$. Suppose
```math
  E=\{h:\ |\Phi(u_jh)|\ge1-r_j\text{ for all }j\},\qquad |E|\le p^\sigma,
  \qquad D=\sum_{j=1}^k\ln(1/r_j).
```
At all sufficiently large primes and all such geometric lists,
```math
     S\ \ge\big(2(1-\sigma)-o(1)\big)
                \frac{\ln p\,\ln\ln n}{k\ln n+D}.                            \tag{1}
```
In particular at the single tolerance $r_j=1/n$ the lower bound is $(1-\sigma-o(1))(\ln p)\ln\ln n/(k\ln n)$. The sharp general-list bound at the same tolerance lacks the diverging factor $\ln\ln n$. The improvement in (1) uses the consecutive powers in the original list; the directions $u_j$ are arbitrary. [Sharp general-list bound](the-sharp-binary-support-cost-of-a-thin-unsigned-spectral-count.md)

## A dimension bound for a small geometric support

It suffices to consider sequences with $S=o(n)$; otherwise a positive linear lower bound dominates (1) on a subsequence. Write $b$ for the dissociated rank. Since $2^b\le e^S$, the measured-rank theorem supplies at this very prime a marked irreducible nontorsion unit polynomial $P$ with degree $d=O(b)$ and logarithmic measure $H=O(b/n)$. Its projection bound on the entire width-$`n`$ word gives at most $\exp[n C(1+w)e^{-2w}]$ native values per modular fiber, where $w\asymp n/b$. Consequently, at a complex root $\alpha$ of $P$,
```math
    nH=O(S),\qquad \ln|S_n(\alpha)|\le(1+o(1))S,\qquad
    d\ln(1+\lfloor n/d\rfloor)\le(1+o(1))S.                                  \tag{2}
```
For the last step, consecutive groups of $d$ powers are rational bases. The number of subset sums is at least the number of independent sublists by deletion and contraction: adding a nonzero vector gains at least one new sum per occupied line in its direction. An independent $i$-tuple has at least $\lfloor n/d\rfloor(d-i)$ continuations in the disjoint bases, giving the asserted count. [Measured-rank lift and its ambiguity estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Counting independent sublists](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

## A second-moment box in all embeddings

For $s$ independent uniform draws from the $n$ sites, let $Q_s$ be the modular collision probability. Before reduction, use the real vector space of all conjugation-symmetric embedding coordinates of $\mathbb Q(\alpha)$, with its squared norm the sum over all $d$ embeddings. At coordinate $z=\sigma(\alpha)$ divide by $A_z=\max(1,|z|^{n-1})$. Each normalized draw has modulus at most one. Thus the expected squared distance from the normalized mean after $s$ draws is at most $ds$. At least half the mass lies within radius $\sqrt{2ds}$ of the mean.

Two distinct native endpoints differ by a nonzero algebraic integer. Its normalized coordinate moduli have product at least $\prod_z A_z^{-1}=e^{-(n-1)H}$. Thus normalized points are separated by at least $\sqrt{d}\exp[-(n-1)H/d]$. Packing balls of half this radius bounds the number of typical endpoints by $(1+2\sqrt{2s}\exp[(n-1)H/d])^d$. Cauchy–Schwarz on the half-mass set, and reduction to $\mathbb F_p$, imply
```math
                  -\ln Q_s\le nH+(d/2)\ln s+O(d).                            \tag{3}
```
In particular the dimension cost is computed from the square root of the number of draws.

For $s_j=\lceil n/r_j\rceil$, the moment $|\Phi(u_jh)|^{2s_j}$ has nonnegative Fourier coefficients and constant coefficient $Q_{s_j}$. The mean of the product is at least $\prod Q_{s_j}$; outside $E$ the product is at most $e^{-2n}$. Consequently
```math
  (1-\sigma)\ln p\le knH+\tfrac d2(k\ln n+D)+O(kd+1).                      \tag{4}
```
Equations (2)–(4) give $d\ge(2(1-\sigma)-o(1))\ln p/(k\ln n+D)$ whenever $S=o(n)$. This lower endpoint has size comparable to $n/\ln n$. The function $t\ln(n/t)$ is increasing for $t=o(n)$ and its logarithmic factor at the lower endpoint is $(1+o(1))\ln\ln n$. Applying (2) proves (1).

## Slowly shrinking radii at large power-basis discriminant

There is an additional gain at arbitrarily slowly diverging $D$ if the measured source in (2) satisfies
```math
          \ln^+(d/\Delta^{1/d})=o(D),\qquad \Delta=|\mathop{\rm disc}P|,
          \qquad D\longrightarrow\infty .                                    \tag{5}
```
In particular it suffices that $\Delta^{1/d}\ge c d$ for any fixed $c>0$. Under (5),
```math
               S\ge\big(2(1-\sigma)-o(1)\big)\frac{\ln p\,\ln D}{D}.           \tag{6}
```
Here (5) is only needed on small-support subsequences; large supports already satisfy (6). The general bounded-measure case does not supply (5). [The power-basis discriminant in finite-width growth estimates](../../solved-conjectures/research/lehmer-mahler-measure/the-discriminant-in-the-loss-between-binary-word-lengths.md)

To prove (6), let $V$ be the integer coordinate matrix of the $n$ powers in the power basis. For an integer digit cap $B\ge1$, every native endpoint in $V[0,B]^n$ with integer digits can be written as $B$ times a binary endpoint plus a lattice point in a parallelepiped $V_I[0,B]^d$, with $I$ a column basis. Indeed take a vertex of the fiber of the endpoint divided by $B$ within $[0,1]^n$. Its nonintegral coordinates belong to an independent column set and can be extended to a basis. Split off the coordinates equal to one. A basis parallelepiped contains at most $|\det V_I|(B+1)^d$ lattice points by using its $|\det V_I|$ coordinate cosets modulo $\mathbb Z^d$. In the embedding matrix of these same columns, scale the row at $z$ by $1/A_z$. Hadamard bounds the normalized determinant by $d^{d/2}$. The change from power-basis coordinates has determinant of absolute value $\sqrt\Delta$. Thus
```math
       |\det V_I|\le e^{(n-1)H}(d/\Delta^{1/d})^{d/2}.
```
Writing $Y_{B+1}$ for native support at digits $0,\ldots,B$, we obtain
```math
   \ln Y_{B+1}\le \ln|S_n(\alpha)|+\ln\binom nd+d\ln(B+1)
                    +nH+(d/2)\ln^+(d/\Delta^{1/d}).                           \tag{7}
```

For the $s_j$ draws center each integer site multiplicity about $\lfloor s_j/n\rfloor$. Choose an odd integer $B$ comparable to $e^{\sqrt D}/\sqrt{r_j}$, and divide each centered multiplicity by $B$, rounding to its nearest integer quotient. The expected magnitude of the quotient is $O(e^{-\sqrt D})$ by the variance bound $s_j/n$ and the fact that any nonzero rounded quotient has magnitude at most twice the original absolute value divided by $B$. An integer-valued variable of mean absolute magnitude $a$ has entropy at most $(1+a)\ln(1+a)-a\ln a+a\ln2$, by comparison of its magnitude to a geometric distribution. The joint entropy of the quotients is therefore $o(n)$. The remainders lie in a translated interval of $B$ consecutive integers. Their native endpoint has entropy at most the right-hand side of (7). The modular endpoint is determined by that remainder sum, the quotients and a deterministic shift. Its collision entropy is bounded by this Shannon entropy. By (2), $\ln\binom nd=O(S)$ along these small-support sequences. Summing over $j$ in (7) and using the same moment product gives
```math
     (1-\sigma)\ln p\le O(kS)+(d/2)D+O(kd\sqrt D)
                        +(kd/2)\ln^+(d/\Delta^{1/d})+o(n).
```
Under (5), $S=o(n)$ forces $d\ge(2(1-\sigma)-o(1))\ln p/D$. At this lower endpoint $\ln(n/d)\sim\ln D$. Monotonicity and (2) give (6).

## Positive growth in the presence of a short collision

Fix $C>0$. On each dyad $X=2^{n-1}<p<2X$, remove at most $X^{o(1)}$ primes. There is a fixed $\delta_0>0$ such that at every retained eligible mark with $S\le\delta_0 n$, **all** modular signed collisions of span at most $C n/\ln n$ vanish at its measured source $\alpha$. Span is the number of consecutive sites from the first to last nonzero coefficient; the relation can be shifted to begin at zero. In particular one such nonzero collision of span $m$ forces $d<m$.

Indeed for all these marks simultaneously the lift uses degrees $O(n)$ and a fixed measure cap, since $b\le S/\ln2$. The bounded-measure polynomial census gives $\exp(O(n/\ln n))$ candidate polynomials across the entire dyad. There are $\exp(O_C(n/\ln n))$ possible signed words of the allowed span. For each such word $W$ and candidate $P$ with $W(\alpha)\ne0$, the nonzero integer $N(W(\alpha))$ has log absolute value at most $d\ln m+mH=O_C(n\ln n)$. Exclude all its dyadic prime divisors. The claimed budget follows, and every surviving modular signed word has to vanish natively. The use of a fixed measure cap keeps the budget subpolynomial even for **fixed** $\delta_0$. [Bounded-measure census at fixed support exponent](counting-primes-with-small-binary-support-at-prescribed-orders.md#one-list-of-algebraic-units-for-the-whole-prime-interval)

At all retained primes, if there exists a nonzero collision of span $m\le c n/\ln n$ and $|E|\le p^\sigma$, then $S\ge c' n$ for some $c'>0$ as soon as
```math
                        ck<(1-\sigma)\ln2.                                   \tag{8}
```
To see this it suffices to consider $S\le\delta_0 n$. Use $d<m$, $nH\le C_0 S$, and $D\le k\ln n$ in (4). This gives
```math
              (1-\sigma)\ln p\le k C_0 S+ck n+O_{c,k}(n/\ln n),
```
proving the assertion with a positive gap in (8). A collision of span $o(n/\ln n)$ always satisfies this condition for fixed $k$ and $\sigma<1$. The argument gives an exponential binary support bound at the original multiplier on these marks. It leaves open the high-order marks without a sufficiently short collision or without the assumed spectral count.
