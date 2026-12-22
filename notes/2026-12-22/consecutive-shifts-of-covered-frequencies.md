# Consecutive shifts of covered frequencies

Consider frequencies whose first several shifts by a multiplier are all covered by ordinary subset sums. Allow the subset sum to change at **every shift**. The two endpoint representations still have to satisfy an exact equation in the number field. This gives an exponential bound in the span of the shifts. At a positive Salem number we obtain matching counts up to a bounded distance from the last possible shift.

The results concern reductions of a fixed polynomial below the measure cutoff. Existence of such a polynomial at a given cutoff is a separate question.

## The shift count

Fix an integer $L\ge68$ and a monic irreducible polynomial $P$ defining a nontorsion unit $\beta$ with $`0<H=\ln M(\beta)<(\ln2)/L`$. Write $d=\deg P$, let $\nu$ count the conjugates on the unit circle, and put $h=d-\nu$. Write $a$ for the number of archimedean places off the unit circle, counting a complex pair **once** in $a$ and twice in $h$. Thus $a\ge2$.

Use any reduction $x$ at an $n$-bit prime $p$ for sufficiently large $n$. Its order exceeds $m=Ln$ since each $\beta^i-1$ for $1\le i\le m$ has nonzero absolute norm at most $`2^d e^{mH}<p`$. Use the [covered set at one precision](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#progressions-at-one-precision),

~~~math
 \begin{aligned}
    A&=\sum_{i=0}^{m-1}\{0,x^i\},
    \\ U&=\{\xi\in\mathbb F_p^\times:\ \exists b\in A\setminus\{0\},
          \ \|\xi b x^i/p\|\le 1/(64mn)\quad(0\le i\lt m)\}.
 \end{aligned}
~~~

The norm signs denote distance to the nearest integer. Allow $T=1$ or an integer $`8n\le T<p`$. Define

~~~math
 \begin{aligned}
    D_T &= \{\xi\in\mathbb F_p^\times:\ k\xi\in U
                                      \quad(1\le k\le T)\},
    \\ G_t(T)&=\{\xi\in\mathbb F_p^\times:\ x^j\xi\in D_T
                                      \quad(0\le j\le t)\},
 \end{aligned}
~~~

where $t\ge0$ is an integer. In particular $D_1=U$ and $D_{8n}$ is the step set in the [progression question (12)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#progressions-at-one-precision).

Use the parameters

~~~math
   \rho=\frac1{64mnT},\qquad
   S=m^\nu e^{mH},\qquad V=\rho^d e^{-mH},\qquad
   X_t=p\rho^d e^{-tH}.
~~~

All implicit constants may depend on $P,L$ and on a fixed $`\epsilon>0`$ where it occurs. They are uniform in the reducing prime, its chosen root, $T$ and $t$.

**Upper bound.** At every span,

~~~math
 \boxed{\displaystyle
     |G_t(T)|\ll pSV(1+tH)^{a-1}e^{-tH}.}                           \tag{1}
~~~

A nonempty set requires $`pV\gg1`$ and $`pSV e^{-tH}\gg1`$. These conclusions also hold when we prescribe just a chain of shifts from zero to $t$, with successive gaps $g$ satisfying $`e^{gH}SV\le c_{P,L}`$ for a sufficiently small positive constant. In particular the gaps may grow logarithmically with $n$.

**Lower bound.** If $`pV\ge e^{\epsilon n}`$, then

~~~math
      |G_t(T)|\gg pSV(1+t)e^{-tH}
             \qquad\left(0\le t\le
                        \min\{m/2,\epsilon n/(2H)\}\right).           \tag{2}
~~~

For $T=1,8n$ a common $`\epsilon>0`$ works since $`LH<\ln2`$. In this range of $t$, (1) and (2) give

~~~math
       \frac{(p-1)|G_t(8n)|}{|G_t(1)|^2}
             \gg n^h\,\frac{e^{tH}}{(1+t)^{2a-3}} .                 \tag{3}
~~~

Here $SV=m^{-h}(64nT)^{-d}$. In particular imposing the same successive shifts on both sets in (12) preserves the obstruction at bounded spans and increases it by an exponential factor at growing spans. When $a=2$ the two sides of (3) are comparable. For a positive Salem number we give the [count through the full range](#the-full-range-at-a-positive-salem-number) below.

## Lifting the endpoints

Write $U_\eta$ for the covered set defined with radius $\eta$ in place of $1/(64mn)$. By the [integer progression bound (1)](long-progressions-of-covered-frequencies.md#one-denominator-for-the-entire-progression),

~~~math
                        U_\rho\subseteq D_T\subseteq U_{8\rho}.      \tag{4}
~~~

For $T=1$ this follows by inclusion. Hence the upper bound uses one denominator per shift, which may depend on that shift. The lower bound will work with the same denominator for all $T$ integer multiples at a given shift.

Use $O=\mathbb Z[\beta]$ and the [numerator lattice and map](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-numerator-lattice) $\Lambda,\pi$. Thus $O\subseteq\Lambda\subseteq p^{-1}O$ is an $O$-module with $\pi:\Lambda\to\mathbb F_p$ surjective, kernel $O$, and $`\pi(bw)=\bar b\pi(w)`$ for $b\in O$, where $\bar b$ is reduction. Every nonzero $w\in\Lambda$ satisfies $`|Nw|\ge1/p`$ for the field norm $N$.

For each conjugate $z$ put

~~~math
    M_z=\begin{cases}
             m,&|z|=1,
             \\ \max(1,|z|^m),&|z|\ne1,
         \end{cases}
    \qquad R_z=\rho\min(1,|z|^{-m}).
~~~

Products over conjugates count a complex pair twice, so the products of these two lists are $S,V$. For each prescribed shift $j$ of a frequency $\xi$ we can take a nonzero binary reading $b_j\in O$ of width $m$ and $w_j\in\Lambda$ with

~~~math
       \pi(w_j)=x^j\xi\bar b_j\ne0,\qquad
       |b_{j,z}|\le C M_z,\qquad |w_{j,z}|\le C R_z .                \tag{5}
~~~

Indeed the centered phases at radius $8\rho$ obey the real recurrence of $P$, since $`8\rho\|P\|_1<1`$. Interpolation at the first and last $d$ positions gives the bounds of the linked numerator argument. The constant $C$ absorbs the factor eight. In particular $`1/p\le |Nw_j|\ll V`$.

At successive prescribed shifts $j,j+g$ we have

~~~math
             \beta^g b_{j+g}w_j-b_j w_{j+g}\in O .
~~~

Its absolute norm is at most $(2C^2)^d e^{gH}SV$. With the stated gap condition this is strictly less than one. For consecutive shifts the condition holds eventually since $SV\to0$ uniformly in $T$. Thus all these differences vanish. Multiplying the ratios gives

~~~math
                  \boxed{\displaystyle
                  \beta^t b_t w_0=b_0 w_t .}                         \tag{6}
~~~

This step uses the small norm bound only at successive shifts. There is no smallness assumption on $e^{tH}SV$.

### Counting one of the two endpoints

Divide each of the four embedding magnitudes in (6) by its upper bound in (5). All normalized magnitudes are at most one. At an expanding conjugate the product for $w_0,b_t$ is at most $`|z|^{-t}`$. At a contracting conjugate the product for $b_0,w_t$ is at most $`|z|^t`$. Multiplying the inequalities gives at most $e^{-2tH}$ because $\beta$ is a unit.

Thus at one endpoint the product of its selected normalized magnitudes is at most $e^{-tH}$. For instance at endpoint zero these are the expanding coordinates of $w_0$ and the contracting coordinates of $b_0$. The other coordinates are bounded by one, giving $`1/p\le |Nb_j||Nw_j|\ll SV e^{-tH}`$ at that endpoint.

Group a complex pair by squaring its normalized magnitude. For the $a$ selected places use bins $`(2^{-k-1},2^{-k}]`$, $k\ge0$. The sum $s$ of the indices satisfies $`s\ge tH/\ln2-a`$. For any fixed list of indices the number of pairs $(b_j,w_j)$ is at most

~~~math
                              O(pSV\,2^{-s}).
~~~

Indeed apply [norm packing (5)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-bound-uniform-in-the-lifted-degree) to each of the two shrunken boxes. The norm lower bounds $1,1/p$ for nonzero points absorb the additive ones in the packing estimates whenever both boxes contribute. Each pair at a specified endpoint determines $\xi$. Summing over at most $\binom{s+a-1}{a-1}$ index lists at each $s$ and over the two endpoints proves (1).

## Varying the support of the denominator

The following lower bound allows us to use shorter binary words near the last shift. For constants $\ell_{\min},C_0$ large enough in terms of $P,L$, define the integer lengths

~~~math
       \mathcal I=\{\ell:\ \max(\ell_{\min},m-t)\le\ell\le m,\quad
                           X_t e^{-\ell H}\ge C_0(1+\ell)\}.
~~~

Then

~~~math
             \boxed{\displaystyle
         |G_t(T)|\gg X_t\sum_{\ell\in\mathcal I}\ell^\nu .}           \tag{7}
~~~

Fix $\ell\in\mathcal I$, set $s=m-\ell$ and take $b=\beta^s c$ with $c$ an ordinary binary reading of width $\ell$. Here $0\le s\le t$. Use the box of numerator radii

~~~math
              \kappa\rho\min(1,|z|^{-(t+\ell)})
~~~

with $`\kappa>0`$ sufficiently small in terms of $P$. By interpolation its points $w\in\Lambda$ give phases of $\pi(w)$ bounded by $\rho$ through the first $t+\ell$ positions. Nonzero points have $\pi(w)\ne0$ by the norm bound in $O$. All nonzero binary readings of width at most $m$ reduce to nonzero readings for large $n$, since their absolute norms are at most $`m^d e^{mH}<p`$.

The frequency $\xi=\pi(w)/\bar b$ satisfies the shift conditions. For $j\le s$ use denominator $\beta^{-j}b$, which still has an ordinary binary representation on the first $m$ positions. For $`s<j\le t`$ use $c$ as denominator and the numerator $\pi(\beta^{j-s}w)$. Its required positions end before $m+t-s=t+\ell$. This proves membership by the first inclusion of (4).

### Coprime representations uniformly in the length

Put $S_\ell=\ell^\nu e^{\ell H}$ and $V_\ell=\rho^d e^{-(t+\ell)H}$. The [binary count and trimming argument (10)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#a-matching-lower-bound-at-every-fixed-polynomial) provides $\gg S_\ell$ choices for $c$ with

~~~math
               |c_z|\asymp
                 \begin{cases}
                    \ell,& |z|=1,
                    \\ \max(1,|z|^\ell),& |z|\ne1.
                 \end{cases}
~~~

This applies uniformly for $\ell\ge\ell_{\min}$ since it is a count at the fixed unit before reduction. In particular $`|Nb|=|Nc|\asymp S_\ell`$.

We claim that $\gg S_\ell pV_\ell$ pairs satisfy $bO+(pw)O=O$. We give the dependence on length in the [coprime pair argument](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#counting-coprime-pairs-in-the-order). Take a fixed large cutoff $Y$ and let $D$ be the product of primes through $Y$. Use the coset $pw\equiv1\bmod DO$ of $D\Lambda$. As $pV_\ell\ge C_0(1+\ell)$, this coset contributes $\gg pV_\ell/D^d$ numerator points once $C_0$ is large enough in terms of $D,P$. Indeed, after scaling by the radii, a short nonzero vector of $\Lambda$ and its multiples by the first $d$ powers of $\beta$ give a basis of a sublattice with lengths $O((pV_\ell)^{-1/d})$. Rounding and stepping in its $D$-multiple gives the asserted count with constant independent of $Y$.

For a maximal ideal $\mathfrak q$ over a prime above the cutoff, put $`f=|O/\mathfrak q|`$. We can omit ideals over $p$ by the norm of $b$. The number of eligible $c$ in $\mathfrak q$ is $O(S_\ell/f)$ by norm packing, and $b\in\mathfrak q$ exactly when $c\in\mathfrak q$. Within the coset, numerator differences for $pw\in\mathfrak q$ have absolute norms at least $D^d f/p$ when nonzero. Thus the number removed for failure of coprimality is at most

~~~math
      O\left(S_\ell(1+\ell)+\frac{S_\ell pV_\ell}{D^d}
                                   \sum_{k>Y}\frac{d}{k^2}\right).
~~~

Here the first term counts at most $O(1+\ell)$ maximal ideals per nonzero $b$ by $`|Nb|\asymp S_\ell`$. Choose $Y$ first, then $C_0$ large enough to absorb that term. This proves the claim.

Within and across all these lengths, coincident frequencies give $b'w-bw'\in O$ of absolute norm $`O(SV)<1`$ since $t+\ell\ge m$. Thus $b'w=bw'$, and coprimality gives $bO=b'O$ by Bézout after multiplication by $p$. Equal absolute norms and $`|Nb|\asymp\ell^\nu e^{\ell H}`$ allow only $O(1)$ possible lengths for the second representation. At each fixed length all denominator magnitudes are comparable in each embedding, so among associates the quotient of any two is a unit in a bounded box. There are only finitely many such units, uniformly in the length. The numerator is then determined. This proves bounded multiplicity and (7) since $S_\ell pV_\ell=X_t\ell^\nu$.

Under the assumptions of (2) all lengths from $m-t$ to $m$ qualify, since $X_t e^{-mH}=pV e^{-tH}\ge e^{\epsilon n/2}$. Summing proves (2).

## The full range at a positive Salem number

Suppose the only off-circle conjugates are $`\alpha=e^H>1`$ and $`\alpha^{-1}>0`$. We use positivity at both. Assume $`pV\ge e^{\epsilon n}`$. Put

~~~math
             W=\min\{m,\lfloor(\ln X_t)/H\rfloor\},
             \qquad B=\max\{1,m-t\}.
~~~

There are fixed constants $`0<c<C`$ such that

~~~math
 \boxed{\begin{aligned}
       X_t\lt c&\quad\Longrightarrow\quad G_t(T)=\varnothing,
       \\ X_t\ge C&\quad\Longrightarrow\quad
                     |G_t(T)|\asymp X_t W^\nu(1+W-B).
 \end{aligned}}                                                       \tag{8}
~~~

In particular the largest $t$ admitting any such frequency is

~~~math
             \frac{\ln p-d\ln(64mnT)}H+O(1).                         \tag{9}
~~~

For $T=1$ the logarithmic deficit from $(\ln p)/H$ is $(2d/H)\ln n+O(1)$, and at $T=8n$ it is $(3d/H)\ln n+O(1)$. The same conclusions hold on any prescribed chains with the gap condition of (1), because the upper bound uses the endpoint equation and the lower bound gives every shift.

### The shorter of the two endpoint words

For each endpoint $j=0,t$ let $i_j,k_j$ be the first and last occupied positions in its denominator word, and let $\ell_j=k_j-i_j+1$. At the two real places geometric summation and positivity give

~~~math
        b_{j,+}\asymp e^{k_jH},\qquad b_{j,-}\asymp e^{-i_jH}.
~~~

Use the endpoint with shorter length $\ell=\min(\ell_0,\ell_t)$, breaking ties arbitrarily. When endpoint zero is chosen set $\delta=m-1-k_0$. Since $k_t\ge\ell-1$, the expanding equation in (6) gives

~~~math
     |w_{0,+}|\ll \rho e^{-mH} e^{(k_0-k_t-t)H}
                       \le \rho e^{-(t+\ell+\delta)H}.
~~~

When endpoint $t$ is chosen set $\delta=i_t$. Since $i_0\le m-\ell$, the contracting equation gives

~~~math
          |w_{t,-}|\ll \rho e^{(i_0-i_t-t)H}
                       \le \rho e^{-(t+\ell+\delta-m)H}.
~~~

In both cases the product of the numerator bounds, multiplied by $p$, is at most a fixed constant times

~~~math
             X_t\min\{e^{-(\ell+\delta)H},e^{-(m-t)H}\}.             \tag{10}
~~~

Here the second bound uses the original box (5). By $`p|Nw_j|\ge1`$ this requires $X_t\gg1$ and $\ell\le W+O(1)$, using also $\ell\le m$. This proves the empty case of (8).

The endpoint, $\ell$ and $\delta$ fix the location of its denominator word. The binary upper count at length $\ell$ is $O(\ell^\nu e^{\ell H})$, by embedding and norm packing after removing the initial shift. Applying norm packing to (10) therefore bounds the count at those indices by

~~~math
              O\left(X_t\ell^\nu
                          e^{-H\max(\delta,m-t-\ell)}\right).
~~~

Summing over integers $\delta\ge0$ gives a factor $O((1+b)e^{-Hb})$ in place of the exponential, where $b=\max(0,m-t-\ell)$. For $X_t\ge C$ with $C$ large, $W\ge B$ because $X_t=pV e^{(m-t)H}$. The sum over $`\ell<B`$ is $O(X_t B^\nu)$ by geometric decay. The lengths from $B$ through $W+O(1)$ give $O(X_t W^\nu(1+W-B))$. This proves the upper bound.

### Summing over the available lengths

For the lower bound in (8) we check that a fixed fraction of the integers from $B$ to $W$ have length comparable to $W$ and satisfy (7). When $t\le\epsilon n/(2H)$ we have $W=m$ and $X_t e^{-mH}\ge e^{\epsilon n/2}$. The upper half of the interval of lengths qualifies.

Suppose $`t>\epsilon n/(2H)`$. If $`B>1`$ then

~~~math
           W-B\ge \min\{t,\lfloor\epsilon n/H\rfloor\}
                  \gg_{P,L,\epsilon}W .
~~~

If $B=1$, the same last comparison holds once $W$ is large. We can guarantee $W$ as large as any fixed constant by choosing $C$ large and then $n$ sufficiently large. Since $X_t\ge e^{WH}$, it suffices to omit the top $O_{P,L}(\ln(2W))$ lengths to make $X_t e^{-\ell H}\ge C_0(1+\ell)$. A fixed fraction in the upper half of $[B,W]$ still qualifies. Thus (7) gives the required lower bound. Finally $X_t$ decreases by the fixed factor $e^{-H}$ per step, proving (9).
