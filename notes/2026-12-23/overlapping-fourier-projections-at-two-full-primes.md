# Overlapping Fourier projections at two full primes

Call a polynomial full at a prime $q$ if it is a polynomial in $X^q$. We estimate the terms of a two-prime test where **both** primes are full for the same irreducible factor. We strip all full powers from that factor at once. A frequency contributing to more than one pair then forces extra divisibility on the other side of the pairing.

## The bound

Use the [circle pairing and optimizer notation](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences). Write $`\mu_F`$ for the sum of Poisson measures at the folded roots of $F$, $`f_a`$ for pushforward under multiplication by $a$, $\mathcal B$ for the pairing and $`\|f\|^2=\mathcal B(f,f)`$. Thus for real bounded densities the pairing is

~~~math
      \mathcal B(f,g)=\mathop{\mathrm{Re}}
           \sum_{j\ge1}\frac{\widehat f(j)\overline{\widehat g(j)}}{j}.
~~~

Let $`d_F=\deg F`$, $`H_F=\ln M(F)`$, and $`h_B`$ be the least positive log measure of a unit of degree at most $B$. Take $t$ sufficiently large and $`0<\delta<10^{-4}`$ with $t^\delta\ge(\ln t)^{20}$. The parameter may vary with $t$. Assume

~~~math
 \begin{gathered}
      h_B\asymp1/t,\qquad s\asymp t/\ln t,\qquad QV=s,\qquad
                         \min(Q,V)\ge t^{0.18},
      \\ 1\le D\le L\le B,\qquad w=Ls^9,\qquad W=Ls^{11}t^8,\qquad
                      \ln W\ll n,\qquad nK\le t^{1+\delta},\qquad
                      1\le K\le t^{2/3+\delta}.
 \end{gathered}
~~~

Let $\mathcal Q$ and $\mathcal R$ be disjoint sets of primes in $[Q,1.1Q]$ and $[0.6V,0.8V]$, respectively. In particular we may use $Q=t^{1/3+10\delta}$ and $V=s/Q$. Let $P$ be a monic irreducible polynomial of a nontorsion unit with degree $d\le L$, log measure $`H<2h_B`$, nonfull at each of the primes in these sets. Take its optimizer $\nu$ of mass $d$ and cap $w+d$ at width $w$, with potential error $`\delta_P`$. Assume

~~~math
             A=\|\nu\|^2\asymp X/s^2,\qquad
             \xi=d(H+\delta_P)\ll A t^{-4/3},\qquad X\ge Dt^{50\delta}.
~~~

Let $`N=\prod_F F^{m_F}`$ be a product of distinct monic irreducible nontorsion unit polynomials with the indicated multiplicities, $`d_N\le D`$ and $`H_N/h_B\ll K`$. For each $F$ let $`\mathcal Q_F,\mathcal R_F`$ be the subsets of the two prime sets at which $F$ is full. Then for any integer $1\le l\le t^\delta$,

~~~math
 \begin{aligned}
     &\left|\sum_F m_F
        \sum_{q\in\mathcal Q_F,\,r\in\mathcal R_F}
                   \mathcal B((\mu_F)_{qr},\nu_l)\right|
     \\ &\qquad\ll \sqrt{l A s nDK}
                     +nDs^2(w+d)/W
             \ll X t^{-23\delta}.
 \end{aligned}                                                       \tag{1}
~~~

The same bound holds with the absolute value taken separately for each pair and factor. In fact the first term gains a factor $t^{-1/6}$ if the sum is restricted to factors with at least $16$ full primes in one of the two sets. For (1) alone one may weaken the assumption on the potential to $\xi\ll A/t$.

## Stripping all the full powers

Fix a contributing factor $F$. Write $`k=|\mathcal Q_F|`$, $`m=|\mathcal R_F|`$, $`M=H_F/h_B`$. Let $b$ be the part of the gcd of the positive exponents in $F$ supported on $`\mathcal Q_F\cup\mathcal R_F`$. Include the entire power of each prime. Thus

~~~math
              F(X)=F_0(X^b),\qquad d_{F_0}=d_F/b,\qquad H_{F_0}=H_F.
~~~

The polynomial $`F_0`$ is irreducible and nonfull at every prime in either set. Folded root measures respect substitution by full pullback, so for each contributing pair

~~~math
       \mathcal B((\mu_F)_{qr},\nu_l)
          =qr\,\mathcal B(\mu_{F_0},(\nu_l)_{b/(qr)}).                \tag{2}
~~~

Use the optimizer $v$ of $`F_0`$ at $`W_0=\lfloor W/b\rfloor`$. Although $b$ may be large, $`W_0/d_{F_0}\gg W/D\gg t^5`$. By the [multiplicity and potential estimates](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) and $`H_F\le H_N\ll K/t\ll1`$,

~~~math
       \|v\|^2\ll n d_F/b,\qquad
       \delta_{F_0}\ll n d_F/W .
~~~

The pushed test on the right of (2) has cap at most $w+d$. Replacing $`\mu_{F_0}`$ by $v$ therefore costs at most $`O(qr(w+d)n d_F/W)`$ in absolute value. There are $O(s)$ pairs for each $F$, and $qr\ll s$. Summing gives the second term in (1).

## A bound on the energy of the test frequencies

Let $`\Pi_a`$ keep just the Fourier frequencies divisible by $a$, so $`\|\Pi_a f\|^2=\|f_a\|^2/a`$. We use two consequences of the [cyclotomic containment](../2026-12-18/the-cyclotomic-field-between-a-unit-and-its-powers.md). For a unit with minimal polynomial $G$ nonfull at every prime dividing a squarefree odd integer $a$, let

~~~math
               e_a(G)=[\mathbb Q(\alpha):\mathbb Q(\alpha^a)]
~~~

for any root $\alpha$ of $G$. Then $`e_a(G)\mid\varphi(a)`$. If $(a,\varphi(a))=1$ and $`d_G\le B`$, one has $`e_a(G)\le H_G/h_B`$. Indeed the relative norm of $\alpha$ to $\mathbb Q(\alpha^a)$ raised to $a$ is $`(\alpha^a)^{e_a(G)}`$. Bézout gives an $`a`$th root of $\alpha^a$ in this field. It generates the field and has log measure $`H_G/e_a(G)`$.

In particular for $G=P$ we have $`e_a(P)=1`$ whenever $a$ is a product of distinct primes in just one of the two sets. The coprimality condition follows by parity and size. By the [rotation estimate (8)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) at this power and the elementary bound $`\|f_l\|^2\le l\|f\|^2`$,

~~~math
         \|\Pi_a\nu_l\|^2\le l(A/a+2\xi).
~~~

Consider the set of all possible positive test frequencies

~~~math
       \mathcal H=\{h\ge1:b\mid hqr
                           \text{ for some }q\in\mathcal Q_F,\ r\in\mathcal R_F\}.
~~~

Suppose one of the two sets of full primes has at least $16$ members. Choose two disjoint groups of eight primes within that set. Each product $`a_i`$ is at least $t^{4/3}$ for large $t$ since every prime is at least $0.6t^{0.18}$. A contributing pair $q,r$ removes only one prime from this set. At least one of the two products therefore divides $b/(qr)$. Every $h\in\mathcal H$ is a multiple of at least one of the two products, so

~~~math
         \sum_{h\in\mathcal H}\frac{|\widehat{\nu_l}(h)|^2}{h}
                \ll l A t^{-4/3}.                                   \tag{3}
~~~

For $`k,m<16`$ use $l A$ as an upper bound.

## Counting the overlaps in the other factor

For $p$ one of the full primes and for $a=qr$ with $q\nmid r-1$ and $r\nmid q-1$, the preceding relative degree argument gives $`e_p(F_0),e_a(F_0)\le M`$. We claim

~~~math
      \|\Pi_j v\|^2\ll n d_{F_0}M/j
                 \qquad(j=p\ \text{or such a product }qr).           \tag{4}
~~~

In fact the powered coincidence count of $`F_0`$ with itself is $`d_{F_0} e_j(F_0)`$, by conjugacy. Apply [powered correlations (2)](separating-cyclotomic-factors-by-averaging-powered-correlations.md#powered-correlations-with-coincidences) to this polynomial and power on both sides, then divide by $j$. The remaining height and potential terms are acceptable because $j\ll s$, $`H_F\ll M/t`$, and $`\delta_{F_0}\ll n D/W`$.

It follows that

~~~math
 \sum_q\|\Pi_q v\|^2+\sum_r\|\Pi_r v\|^2+
             \sum_{q,r}\|\Pi_{qr}v\|^2\ll n d_{F_0}M ,               \tag{5}
~~~

where the sums for this factor run over its full primes. Indeed the sums of reciprocals over the two windows are bounded. If $q\mid r-1$, use $`\|\Pi_{qr}v\|\le\|\Pi_r v\|`$. Each $r-1$ has $O(1)$ such prime divisors since $q\gg t^{0.18}$. The case $r\mid q-1$ is symmetric.

For $h\in\mathcal H$ write $`I_h`$ for the set of pairs with $b\mid hqr$. The number $b/\gcd(b,h)$ is $1$, $q$, $r$ or $qr$ for each pair in $`I_h`$. Thus for a fixed pair, writing $j=hqr/b$, one has

~~~math
              |I_h|\le 1+m\,\mathbf1_{r\mid j}
                         +k\,\mathbf1_{q\mid j}
                         +km\,\mathbf1_{qr\mid j}.
~~~

Indeed a missing factor $qr$ determines both primes. A missing factor $q$ determines just $q$, and then $r\mid j$. A missing factor $r$ gives the other single-prime case, and $b\mid h$ implies $qr\mid j$.

To handle absolute values attach arbitrary signs $`\sigma_{qr}\in\{1,-1\}`$. The signed sum for $F$ in (2), with $v$ in place of $`\mu_{F_0}`$, is the real part of

~~~math
       b\sum_{h\in\mathcal H}\frac{\overline{\widehat{\nu_l}(h)}}h
                   \sum_{(q,r)\in I_h}\sigma_{qr}\,\widehat v(hqr/b).
~~~

Apply Cauchy–Schwarz inside each $`I_h`$ and then in $h$. The factor multiplying the test energy in the squared bound satisfies

~~~math
 \begin{aligned}
    b^2\sum_{h\in\mathcal H}\frac{|I_h|}{h}
                   \sum_{(q,r)\in I_h}|\widehat v(hqr/b)|^2
    &\le b\sum_{q,r}qr\left(\|v\|^2+m\|\Pi_r v\|^2
                     +k\|\Pi_q v\|^2+km\|\Pi_{qr}v\|^2\right)
    \\ &\ll s n d_F M\,km .
 \end{aligned}
~~~

For the last line use (5) and $`b d_{F_0}=d_F`$. This is the step that pays only once for the overlapping frequencies.

Combining with (3) gives an upper bound for the absolute sum at $F$ of

~~~math
       O\left(\sqrt{l A s n d_F M}
                    \sqrt{km\,t^{-4/3}}\right)
~~~

in the large case. Since $km\ll QV=s\ll t$, the second factor is $O(t^{-1/6})$. In the small case the bound is $`O(\sqrt{l A s n d_F M})`$ since $km$ is bounded. Finally

~~~math
       \sum_F m_F\sqrt{d_F H_F/h_B}
               \le \sqrt{d_N H_N/h_B}\ll \sqrt{D K}.
~~~

This proves the first inequality of (1). Under the weaker assumption $\xi\ll A/t$, the right side of (3) becomes $O(l A/t)$, which still suffices since $km\ll t$. Dividing the main term of (1) by $X$ gives $O(\sqrt{l nKD/(sX)})=O(t^{-24\delta}\sqrt{\ln t})$, and the error divided by $X$ is $O(nD/(t^8 X))$. Since $K\ge1$ we have $n\ll t^{1+\delta}$ and this last error is negligible.
