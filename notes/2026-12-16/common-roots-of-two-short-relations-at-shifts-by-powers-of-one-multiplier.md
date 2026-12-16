# Common roots of two relations at shifts by powers of one multiplier

Let $p$ be prime, let $x\in\mathbb F_p^\times$ have order at least $n=\lceil\log_2p\rceil$, and let $Y$ count the distinct binary subset sums of its first $n$ powers. Choose two nonconstant monic integer polynomials $F,G$ of degrees $b,c$, with coefficients in $\{-1,0,1\}$. At each positive stride $j$ put

~~~math
          \nu_j=\deg\gcd_{\mathbb F_p[Y]}(F(Y),G(Y+x^j)),\qquad L=bc.
~~~

Thus every $y$ at which the two signed relations hold at $y,y+x^j$ contributes to $\nu_j$. This degree also counts common roots in extension fields and retains their common multiplicities. At **every prime**, for any finite choice of positive strides $J$,

~~~math
    \sum_{j\in J}\left(\frac{\nu_j}{bc}
              -\frac{\ln 10}{12}-\frac{3j}{110n}\right)_+>\frac13
       \quad\Longrightarrow\quad Y>e^{n/55}.                              \tag{1}
~~~

Here $u_+=\max(u,0)$. Both polynomials and all shifts can be chosen after seeing the prime. For smaller target growth rates the tolerances decrease as in (5) below. The earlier two-residue bound compares the full binary collision probabilities at an individual pair on a density-one set of primes. [Two residues separated by a root of a power](binary-collisions-at-two-residues-separated-by-a-root-of-a-power.md)

## A single additive resultant for all shifts

Allow arbitrary nonconstant monic integer $F,G$, and put $h_F=(\ln M(F))/b$, $h_G=(\ln M(G))/c$. Suppose a nontorsion algebraic unit $\alpha$ reduces to $x$ at a prime ideal $\mathfrak p$ above $p$. Set $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)$ and $d_j=[\mathbb Q(\alpha^j):\mathbb Q]$. Then

~~~math
   \sum_{j\ge1}d_j(\nu_j-T_j)_+\le L,\qquad
   T_j=\frac{L}{\ln p}\big[d(\ln6+h_F+h_G)+jH\big].                    \tag{2}
~~~

For signed $F,G$, replace $\ln6+h_F+h_G$ by $\ln10$. The sum allows all positive strides, even if some shifts coincide in the prime field.

Define the monic $R(T)=\prod_{F(u)=G(v)=0}(T+u-v)$, with multiplicities. This integral polynomial of degree $L$ is the resultant of $F(U)$ and $G(U+T)$ in $U$. We have $\|R\|_1\le 3^L M(F)^c M(G)^b$, by bounding each $1+|u|+|v|$ by $3\max(1,|u|)\max(1,|v|)$. Signed monic polynomials have every root of modulus less than two, by dominance of the highest term on $|U|\ge2$. This gives $\|R\|_1\le5^L$ in that case.

Let $R^{[s]}(T)$ denote the coefficient of $V^s$ in $R(T+V)$. Thus $\|R^{[s]}\|_1\le 2^L\|R\|_1$. At $a=\alpha^j$ we claim

~~~math
           R^{[s]}(a)\in\mathfrak p^{\max(\nu_j-s,0)}.                    \tag{3}
~~~

Take the Sylvester matrix of $F(U),G(U+a+V)$. At $V=0$ its reduction over the residue field has corank $\nu_j$. Indeed the kernel of the polynomial combination map consists of the two coprime quotients by their gcd, with opposite signs and multiplied by a common polynomial of degree less than the gcd degree. Extending $\mathbb F_p$ to the residue field preserves that degree. Expand its determinant by multilinearity of the columns. Each summand of the coefficient of $V^s$ changes at most $s$ columns of the constant matrix, so its residual corank is at least $\nu_j-s$. Over the discrete valuation ring at $\mathfrak p$, a square matrix of residual corank $r$ has determinant divisible by the $r$th power of its maximal ideal, by diagonal reduction over the ring. This proves (3). If the residue degree is $f$, a nonzero algebraic integer in $\mathfrak p^r$ has absolute norm divisible by $p^{fr}$. The bound below only uses $f\ge1$ and allows ramification. A root of a minimal polynomial modulo $p$ supplies such a prime ideal by extending the corresponding maximal ideal of $\mathbb Z[\alpha]$ to the ring of integers.

Take $m_j$ to be the exact multiplicity of $a$ in $R$, including zero. Then $R^{[m_j]}(a)\ne0$. Its absolute norm has logarithm at most

~~~math
                   d\ln(2^L\|R\|_1)+LjH,                                 \tag{4}
~~~

by evaluating at all conjugates of $\alpha$ and using $\deg R^{[m_j]}\le L$. Equations (3) and (4) give $\nu_j\le m_j+T_j$. The absolute logarithmic Weil heights of $\alpha^j$ are $jH/d$, all distinct since $H>0$. Their minimal polynomials are therefore pairwise distinct. Each contributes $d_j m_j$ degrees to $R$, proving (2).

## Bounds from the observed binary sum count

Write $g=(\ln Y)/n$. For $g\le1/55$ the marked inverse estimate gives $d\le(\ln p)/12$ and $H<3/160$. Such a mark necessarily has $n\ge256$, so $(\ln p)/n>11/16$. For every $j$, the relative norm $\beta=N_{\mathbb Q(\alpha)/\mathbb Q(\alpha^j)}\alpha$ is a nontorsion unit, since $\beta^j=(\alpha^j)^{d/d_j}$. It has degree at most $d_j$ and $\ln M(\beta)\le H$ by the height inequality for a product of its relative conjugates. A nontorsion quadratic unit has measure at least $(1+\sqrt5)/2$: its expanding root has absolute value $r>1$ and either $r-r^{-1}$ is a positive integer or $r+r^{-1}$ is an integer at least three. Nonreal quadratic units have modulus one, and rational units are torsion. Thus $d_j\ge3$ for every $j$. Substitution in (2) proves (1). [Fixed-scale marked inverse and degree bound](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

More generally, for every sufficiently small fixed $\lambda>0$ at all sufficiently large primes, even one stride satisfying

~~~math
      \frac{\nu_j}{bc}>
        \frac{4\lambda}{\ln2}
          \left(\frac{\ln10}{\ln(1/\lambda)}+\frac jn\right)
             \quad\Longrightarrow\quad Y>e^{\lambda n}.                   \tag{5}
~~~

Indeed, if $g\le\lambda$, the variable-rate inverse gives $H\le(1+o(1))\lambda$ and $d/n\le(1+o(1))\lambda/\ln(1/\lambda)$ as $\lambda\downarrow0$. Also $1/d_j\le\lambda^2$ uniformly for sufficiently small $\lambda$. Otherwise $\beta$ would have degree at most $\lambda^{-2}$ and log measure $O(\lambda)$, contrary to the effective lower bound of order $(\ln\ln D/\ln D)^3$ for degrees up to $D$, with bounded degrees handled by finiteness. Now $\nu_j/L\le 1/d_j+T_j/L$ by (2); $\ln p/n\to\ln2$, and the $\lambda^2$ term is absorbed by the first tolerance in (5). This gives a sufficient condition involving just two relations and their shared roots. Establishing that eligible multipliers always have such a pair remains open. [Simultaneous variable-rate bounds, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Voutier, effective lower bound, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)
