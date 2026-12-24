# One multiplier set for all the binary splits at a minimum

## Consequence of failure at the minimizing prime itself

At an odd prime $p$ of bit length $n$ take $x$ of order at least $n$. Write $`A_n(x)`$ for the binary sums of the first $n$ powers and $`s=n^{-1}\ln|A_n(x)|`$. A pair is minimizing if $`|A_n(x)|`$ is least among all eligible pairs of this bit length.

Assume uniform exponential growth fails. Outside a set $\mathcal E$ of band indices with $`\sum_{j\in\mathcal E}1/j\lt\infty`$, the following holds for **every** sufficiently large $j$, every $2^j\le n\lt 2^{j+1}$ and every minimizing pair. We have $s\to0$ uniformly. Put

~~~math
    w=\lfloor n s^{1/24}\rfloor,\qquad
    L=\lfloor n^{s^{-1/24}}\rfloor,\qquad
    R=2^{\lfloor\log_2(c/s)\rfloor}
~~~

for an absolute sufficiently small $c>0$. Use the [collision test (2)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#two-ordinary-counts-determine-the-required-number-of-extra-positions) **at length $n$** to mark the digits. At each power of two $1\le r\le R$, use the first $`\log_2 r`$ marked digits of the exponent to partition the sites. Write $`J_a(N)`$ for the positions in $[0,N)$ with a given assignment $a$ of those digits. At $r=1$ use the whole interval.

**Theorem.** There is one set $`\mathcal C\subseteq\mathbb F_p^\times`$ with

~~~math
                      \ln|\mathcal C|=(1+o(1))ws                     \tag{1}
~~~

that works simultaneously for **every** such $r$, every integer $n s^{1/10000}\le N\le n$ and every assignment $a$. There is a center $`y_{r,N,a}`$ such that for all independent integer choices with $`\sum_{c'\in\mathcal C}|e_{c',i}|\le L`$ at each input position,

~~~math
 \boxed{\displaystyle
  \#\left\{B\subseteq J_a(N):
        \sum_{j\in B}x^j=y_{r,N,a}+
         \sum_{i=0}^{N-w-1}\sum_{c'\in\mathcal C}e_{c',i}c'x^i\right\}
          \ \ge\ 2^{|J_a(N)|}\exp\big(-Ns(1+C(rs)^{1/250})\big).}      \tag{2}
~~~

Here $C$ is absolute. The same conclusion holds on translated intervals if both lists of exponents are translated and the center is scaled accordingly. Thus whenever $rs\to0$, **each** of the $r$ outputs pays only $(1+o(1))Ns$ in log probability. The log size in (1) and this leading cost cannot be improved. The theorem does not require the minimizing inputs to arise from a fixed unit or to have small doubling on a specified power scale.

The common set matters even when considering two levels of the partition. One can choose input arrays independently for all the disjoint sets at the finer level and then use the same multipliers with new arrays on any of the larger sets. No assertion of compatibility between chosen binary representatives on overlapping sets is needed.

## The sizes in the tower of fields

Use the exceptional bands and [bounds (3)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) there. Each pair has a lift $\alpha$ of degree $d$ and log measure $H$ with

~~~math
       0\le s-H\ll d\ln(4n)/n,\qquad
       d\ln(4n)\ll n s^{13/12}/\ln(1/s),\qquad
       1/H\ll\ln^3(2d).                                             \tag{3}
~~~

In particular $H\sim s$ and $d\to\infty$. All binary comparisons and comparisons of two differences through width $n$ agree at the lift since $(4n)^d e^{nH}\lt p$.

Use the notation of the [digit selection and relative trace formula (6)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#selecting-the-digits-by-collisions) separately for each $r$. The selection proof there uses only $rH$ small, $nH/d\gg\ln n$ with ratio tending to infinity, and $rd=o(n)$. All hold by (3). At $r=1$ stop before the first step. At a given level let $B$ denote the period, $t=[\mathbb Q(\alpha):\mathbb Q(\alpha^B)]$, and $T$ the residues using only the unmarked bits below the stopping digit, including that digit position in the available range. Thus

~~~math
 B=rt,\quad |T|=t,\quad \beta=\alpha^B,\quad
 D=\deg\beta=d/t,\quad h=\ln M(\beta)=rH.
~~~

Use $B=t=1$ and $`T=\{0\}`$ at level one. The residues for an assignment are $a+T$ where the ones of $a$ use only marked positions. Write $P$ for the minimal polynomial of $\beta$ and $`l_*=\lceil n/B\rceil`$. For $l'$ the number of sites of any one residue below $N$ we have

~~~math
 \begin{aligned}
  \frac{D\ln(4n)}{l_*h}&\ll \frac{s^{1/12}}{\ln(1/s)},&
   \qquad \tfrac12 l_*s^{1/10000}&\le l'\le l_* ,
  \\ |J_a(N)|&=\frac Nr+O(t),&
   \qquad \frac BN &\ll\frac{s^{1/12-1/10000}}{\ln(4n)\ln(1/s)} .
 \end{aligned}                                                       \tag{4}
~~~

These follow from $BD=rd$ and $B\le rd$. The number of levels is $O(\ln(1/s))$.

## A short multiple for each level

At each level choose a penalty

~~~math
            \lambda=
            \begin{cases}
             2h,&h\ge s^{1/40},
             \\ h^{1/100},&h\lt s^{1/40}.
            \end{cases}
~~~

We use the same penalty at that level for both the short polynomial and the rounding multiple below. Take $`U=\lceil C_0 D\ln(2d)/h\rceil`$ with sufficiently large absolute $`C_0`$. Use the [finite optimizer (8)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#choosing-a-multiple-at-a-finite-width) at starting width $U$ and terminal parameter $2U$. This gives $`j_0\in[U,2U)`$ and a monic multiple $`Q_0`$ of $P$ of degree at most $`j_0/2`$. The [short projection argument (7)–(9)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#two-widths-for-one-polynomial) works unchanged. Indeed replacing $2h$ by $\lambda\ge2h$ only strengthens the penalty on the extra degree in (7). We get

~~~math
   G=Q_0(G_0+P G_1),\quad G_0\in\mathbb Z[X],\quad G_1\in\mathbb R[X],
   \quad \deg G\lt j_0,\quad
   \|G\|_2\le(2d)^{-100},\quad c_*=G'(\beta)\ne0 .
~~~

Here and in (4)–(10) the short data depend on the level $r$ unless otherwise indicated.

For $K=\mathbb Q(\beta)$, $\xi$ integral in $K$, and $\sigma$ running over embeddings of $K$, put

~~~math
    U_\xi(X)=\sum_\sigma\sigma(\xi)\frac{G(X)}{X-\sigma\beta},
       \qquad b_r=t c_* ,\qquad
    V_r(X)=U_t(X^B).
~~~

By [trace interpolation (13)–(14)](disjoint-binary-outputs-from-collisions-at-successive-squares.md#an-alphabet-common-to-all-the-sets), $`U_\xi`$ is integral modulo $`Q_0`$, has value $`c_*\xi`$ at $\beta$, and $`U_\xi\bmod Q_0`$ is annihilated by $P$. The real polynomial $`V_r`$ represents the algebraic integer $`b_r`$ simultaneously at every conjugate of $\alpha$. In particular $`b_r\in\mathbb Z[\alpha]`$. In the following display $`\mathop{\mathrm{Tr}}`$ is the relative trace from $\mathbb Q(\alpha)$ to $K$. By the same small coefficient bound,

~~~math
   \deg V_r\lt B j_0,\qquad \|V_r\|_1\le1,\qquad
      B\max_{|v|\lt B}\|U_{\mathop{\mathrm{Tr}}(\alpha^v)}\|_1\le h/10.
                                                                         \tag{5}
~~~

In particular the short polynomial lengths, now in the original exponents, satisfy

~~~math
    J:=\sum_{r} B_r j_{0,r}
         \ll \frac{d\ln(2d)}H\ln(1/s)
         \ll n s^{1/12}=o(w).                                        \tag{6}
~~~

## Why multiplying the scalars preserves integrality

Let $`P_\alpha`$ be the minimal polynomial of $\alpha$. First take a real polynomial $S$ integral modulo $`P_\alpha`$ and split it into

~~~math
            S(X)=\sum_{j=0}^{B-1}X^j S_j(X^B).
~~~

For any output residue $u'\in a+T$, form the polynomial

~~~math
         M_{u'}(S)=\sum_{j=0}^{B-1}
                    U_{\mathop{\mathrm{Tr}}(\alpha^{j-u'})} S_j .         \tag{7}
~~~

We claim that (7) is integral modulo $`Q_0`$, even though the $`S_j`$ themselves can have nonintegral remainders modulo $P$. In fact it suffices by real linearity and (13) of the cited trace interpolation to show that $`P_\alpha\mid S`$ over the reals implies $`Q_0\mid M_{u'}(S)`$ over the reals. In this case use the expression

~~~math
 M_{u'}(S)(X)=
     \sum_\sigma \frac{G(X)}{X-\sigma\beta}
              \sum_{j=0}^{B-1}\sigma\big(\mathop{\mathrm{Tr}}(\alpha^{j-u'})\big)
                                 S_j(X).
~~~

At $X=\sigma\beta$ the inner sum equals
$`\sum_{\tau\mid\sigma}(\tau\alpha)^{-u'} S(\tau\alpha)=0`$,
where $\tau$ runs over the embeddings extending $\sigma$. Thus each term is divisible by $G$, proving the claim. Also the relative trace identity gives

~~~math
            \sum_{u'\in a+T}\alpha^{u'} M_{u'}(S)(\beta)
                          =b_r S(\alpha)                              \tag{8}
~~~

in the real embedding space. Both statements are valid for any degree of $S$.

Choose $q=w-J-d-2$. As in the [parallelepiped argument](disjoint-binary-outputs-from-collisions-at-successive-squares.md#an-alphabet-common-to-all-the-sets), now at $\alpha$ itself, there is a set $\mathcal V$ of nonzero elements of $\mathbb Z[\alpha]$ with

~~~math
 \ln|\mathcal V|\ge qH-d\ln(2dL)-O(1)
                          \ge (1-o(1))ws .
~~~

Indeed $q\sim w$ and $d\ln(2dL)\ll n s^{1+1/24}/\ln(1/s)=o(ws)$ by (3). Each $v\in\mathcal V$ has a real representative $`R_v`$ modulo $`P_\alpha`$ supported on the same $d$ sites below $q+d$, with each coefficient bounded by $1/(dL)$. Take the letters

~~~math
                   c_v=v\prod_{r} b_r \qquad(v\in\mathcal V),          \tag{9}
~~~

where the product runs over all levels, including level one. These are distinct and nonzero.

For the requested array and length at level $r$ take

~~~math
       S(X)=\left(\prod_{r'\ne r} V_{r'}(X)\right)
              \sum_{i=0}^{N-w-1} X^i
                      \sum_{v\in\mathcal V}e_{c_v,i}R_v(X).
~~~

This polynomial is integral modulo $`P_\alpha`$. Before multiplying by the product its coefficients have modulus at most one, because each of the $d$ common positions contributes at most $1/d$. The product has coefficient one-norm at most one. Thus by (5) each coefficient of (7) has modulus at most $h/10$. Moreover

~~~math
                 \deg S\le N-w-1+q+d-1+J-Bj_0
                         \le N-Bj_0-4.
~~~

Consequently every (7) fits into $\lfloor N/B\rfloor$ sites, since its degree is at most $`\lfloor(\deg S)/B\rfloor+j_0-1`$. By (8) these integral remainders give precisely the requested sum of the letters (9). Nothing was chosen anew about the letters after fixing $r,N$ or the assignment.

## Two multiplicity estimates

We count representations in each output residue of length $l'$. We can use any selected later multiple $Q'$ at the **same** penalty, since $`P\mid Q'\mid Q_0`$ by nesting. We add a center for this residue before counting. Its contribution to the final center is its value at $\beta$ multiplied by $\alpha^{u'}$.

First suppose $h\ge s^{1/40}$. Use the second width $`U_1=\lceil C_0 D\ln(2d)/h^2\rceil`$ as in [the two-width construction](disjoint-binary-outputs-from-collisions-at-successive-squares.md#two-widths-for-one-polynomial). The required ratio $`U_1/(l'h^2)`$ tends to zero, because by (4)

~~~math
      \frac{D\ln(2d)}{l'h^4}\ll
       \frac{s^{1/12-1/10000}}{h^3\ln(1/s)}=o(1).
~~~

The [integer center and finite rounding argument](disjoint-binary-outputs-from-collisions-at-successive-squares.md#counting-representations-on-all-the-residues) therefore applies to (7), yielding log multiplicity at least

~~~math
                l'\big(\ln 2-h-O(h^2\ln^3(1/h))\big).               \tag{10}
~~~

If $h\lt s^{1/40}$ use the [successive multiples estimate (3)–(5)](one-alphabet-for-many-lengths-at-the-minimizing-prime.md#a-finite-statement-for-varying-polynomials) with terminal parameter $`l_*`$ and base polynomial $P$. Indeed, writing $`E_P`$ for the excess there, the [squarefree bound (7)](finite-entropy-rounding-from-the-gram-determinants-of-a-word.md#choosing-a-multiple-at-a-finite-width) and (4) give

~~~math
          D+E_P(l_*)\ll D\ln(4n)=o(l_* h^{1+1/20})
~~~

since $h\ge H\sim s$. We have $`l'\ge l_* h^{1/200}/2`$ by (4) since $h^{1/200}\le s^{1/8000}$. That construction takes its first optimizer at width comparable to $`l_* h^{1/50}`$ and penalty $h^{1/100}$. This is later than $`j_0`$ since $`j_0/l_*\ll s^{1/12}/\ln(1/s)`$. Thus its selected multiple $Q'$ divides $`Q_0`$.

Take its [integral center](one-alphabet-for-many-lengths-at-the-minimizing-prime.md#passing-to-the-next-quotient). The initial sign offsets have sup norm at most $2\cdot10^{-6}$ and squared norm $`O(\deg Q')=O(l_*h^{1+4/100})`$. Adding twice the coefficients of (7) keeps the sup norm below $1/1000$ and the squared norm below $`l_*h^{1+1/100}`$ for small $h$. Thus the log multiplicity is at least

~~~math
          l'(\ln2-h)-O\left(l_* h^{1+1/100}\ln^3(1/h)\right).
~~~

The error is $O(l'h^{1+1/250})$ by $`l'\ge l_*h^{1/200}/2`$. The same error bound holds in (10). Multiply the numbers of choices over the disjoint residues. By (4),

~~~math
       |J_a(N)|h=NH(1+O(B/N))
                    \le Ns(1+O((rs)^{1/250})).
~~~

This proves (2) after reduction to the prime. At $N=n$ differences of singleton and zero outputs represent the letters (9), so their distinctness and nonvanishing survive reduction by (3). One may thin the set to achieve (1).

The [upper estimates at a minimizing pair](one-alphabet-for-many-lengths-at-the-minimizing-prime.md#returning-to-the-minimizing-prime) apply with our $w$ as well. The log size at level one is at most $wH+O(d\ln(2n))=(1+o(1))ws$ by (3). On each output the distinct targets using just zero and one letter number at least $\exp((N-w)H)$ by the ordinary binary rate. Their representation sets are disjoint, so some target has probability at most $\exp(-(1-o(1))Ns)$ since $w/N=o(1)$. This proves sharpness.

## An equivalent finite exclusion at the minima

Here is a version without a choice of small constants. For each $n$ take any minimizing input and put $`A=A_n(x)`$. Use $m=\lfloor n/2\rfloor$. At each level, for each set of sites $J$ from the digit test at length $n$, form the popular sums

~~~math
    P_J=\left\{z:
       \#\{B\subseteq J:\textstyle\sum_{i\in B} x^i=z\}
                        \ge 2^{|J|}|A|^{-1-s^{1/300}}\right\}.
~~~

For a set of nonzero multipliers $E$ write $`D_E=\{0\}\cup E\cup(-E)`$ and use $`nD_E`$ for the sum of $n$ copies. Fix an integer $b\ge1$. Call the test successful if the first $b$ marks exist and there is a **single** $E$ with $`|E|^3\ge |A|`$ such that, for every $J$ at levels $1,2,4,\ldots,2^b$, some translate of

~~~math
                         \sum_{i=0}^{m-1} x^i(n D_E)                 \tag{11}
~~~

lies in $`P_J`$.

Uniform exponential growth is equivalent to the following statement. **For some fixed $b$, the band indices $j$ for which the test fails at some minimizing pair at some $2^j\le n\lt 2^{j+1}$ have divergent reciprocal sum.** In particular, to establish it one may use just $n=2^j$ and one selected minimizer there in each such band.

Indeed if $s\ge\kappa>0$ uniformly at large lengths, choose $2^b>2\ln2/\kappa$. At the last level some output has at most $n/2^b$ sites. Even one nonzero letter needs $`|A_m(x)|\ge\sqrt{|A|/2}`$ targets by concatenation, so every large band qualifies.

Conversely under failure repeat the proof of (1)–(2) at $N=n$ with $w=n-m$ and $L=n$. Only the choice of $q$ and the parallelepiped in (9) change. Indeed $J+d=o(n)$ in (6), $q\sim n/2$, and $d\ln(2dn)=o(ns)$, so the log number of available letters is at least $(1/2-o(1))ns$. All the bounds for (7) and the multiplicity proof still apply. At all the finitely many levels through $2^b$ we have $C(rs)^{1/250}\le s^{1/300}$ eventually. The construction therefore succeeds for every minimizing pair in every sufficiently large nonexceptional band. The excluded bands have summable reciprocals.

This argument leaves the divergence assertion open. The simultaneous test (11) concerns one common input set in the original prime cycle, with no algebraic field or varying degree in its definition.
