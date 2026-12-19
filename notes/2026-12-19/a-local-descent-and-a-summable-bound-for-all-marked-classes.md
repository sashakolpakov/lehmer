# A local descent and a summable bound for all marked classes

The [prime-stride estimate](almost-the-entire-log-count-in-the-marked-class-at-many-prime-strides.md) allows an exceptional set of primes of log product about $\ln n$. At a minimum even just within one prime field, **every eligible integer** $q$ well above $(\ln n/\ln\ln n)^{3/4}$ recovers almost the entire log count in the marked class. The same holds at any multiplier passing a short list of comparisons for this particular $q$.

At low rates the estimate also depends on the decrease of the rate under doubling. This gives a summable bound at each individual prime and, in the vanishing-rate case, almost complete recovery **simultaneously at all integer strides** outside a set of dyadic bands of finite harmonic sum. The multiplier can be any exact minimizer. These statements concern the marked class, which allows cancellation with all the other classes.

## Finite comparisons at a single prime

Let $p$ be an odd prime, $b=\lceil\log_2 p\rceil$, $1\le n\le b$ and $x\in\mathbb F_p^\times$ of order at least $b$. Write

~~~math
 \begin{aligned}
   B_v(z)&=\left\{\sum_{i=0}^{v-1} c_i z^i:c_i\in\{0,1\}\right\},
     & L_v(z)&=\ln|B_v(z)|,
   \\ S&=L_n(x), & \rho&=S/n,
   \\ Q&=2S-L_{2n}(x), &
   A&=\frac{\ln(2n)\,\rho^{1/3}}{\ln(1/\rho)}\frac{Q}{S}.
 \end{aligned}
~~~

For an integer $q\ge2$ put

~~~math
 \begin{aligned}
    T_q&=\left\{\sum_{i=0}^{n-1} a_{qi}x^{qi}:
        a_j\in\{-1,0,1\},\quad \sum_{j=0}^{qn-1} a_j x^j=0\right\},
    \\ S_q&=L_n(x^q),\qquad \tau_q=\ln|T_q|,\qquad
             \delta_q=(1-\tau_q/S_q)_+ .
 \end{aligned}
~~~

Call $q$ eligible if $x^q$ has order at least $b$. The local comparison at $q$ is

~~~math
 \boxed{\displaystyle
   L_n(z)\ge S\quad\text{for all }z\text{ of order at least }b
   \text{ in }\{x^q\}\cup
   \{x^g\omega: g\mid q,\ 1\le g\lt q,\ \omega^q=1\text{ in }\mathbb F_p\}.}
                                                                       \tag{1}
~~~

It holds at every minimizer among the multipliers of order at least $b$ at this one prime. For prime $q$ it only tests the power and the twists of $x$.

**Theorem 1.** Assume (1). With absolute constants, for sufficiently small $\rho$ we have

~~~math
 \boxed{\begin{aligned}
    \delta_q&\ll A/q &&(2\le q\le 1/(100\rho)),
    \\ \delta_q&\ll A/q+\rho &&(q\ge2,\quad A\rho\le c).
 \end{aligned}}                                                       \tag{2}
~~~

Here $c>0$ is sufficiently small. Neither assertion requires eligibility. At $n=b$, for **every** rate and every eligible $q$,

~~~math
 \boxed{\displaystyle
      \delta_q\ll\min\left\{\frac1{q\rho},\frac A q+\rho\right\}
                       \ll \frac{U}{q}+\frac1{\sqrt q},\qquad
      U=\left(\frac{\ln(2n)}{\ln\ln(2n)}\right)^{3/4}}                  \tag{3}
~~~

for sufficiently large $n$. Thus, at the full width, every eligible $q\ge C U$ recovers at least half the log count for an absolute $C$. For example, if the order of $x$ is at least $2C n U$ and $x$ is minimizing, this includes the entire interval $[C U,2C U]$. The loss tends uniformly to zero when $q/U\to\infty$.

There is a stronger conclusion at rates $\rho\le C_0(\ln\ln n/\ln n)^3$. Then $A\ll_{C_0} Q/S$, so a sufficiently large **fixed** stride already recovers half the log count under (1). If also $Q/S\to0$, the losses tend uniformly to zero over all $q$ passing (1).

**Summable strengthening.** For sufficiently small $\rho$ and $A$, let $\mathcal I$ be the set of all integers $q\ge2$ passing (1). With an absolute $C$, put

~~~math
  \delta_q^*=
     \begin{cases}
      \delta_q & q\le 1/(100\rho),
      \\ (\delta_q-C\rho)_+ & q>1/(100\rho).
     \end{cases}
~~~

For any fixed $0<\epsilon\le1$,

~~~math
 \boxed{\displaystyle
       \delta_q^*\ll A q^{-3/2}\quad(q\in\mathcal I),\qquad
       \sum_{q\in\mathcal I} q^{1-\epsilon}\delta_q^*
                                      \ll_\epsilon A .}                \tag{3a}
~~~

Thus even with no weight discounting large strides, the sum of the losses through $1/(100\rho)$ at a minimizing multiplier is $O(A)$. This uses the divisibility of the possible relative degrees.

## A common unit and its powers

For small $\rho$ choose a nontorsion algebraic unit $\alpha$ reducing to $x$ with least native log count $S_0=L_n(\alpha)$. Use $H(u)=\ln M(u)$ for log Mahler measure, $H=H(\alpha)$, $d=\deg\alpha$ and $D=d\ln(2n)/S$. Then

~~~math
      nH\le S,\qquad
      d\ll Q\,\frac{\rho^{1/3}}{\ln(1/\rho)},\qquad D\ll A.           \tag{4}
~~~

Indeed the [small native model and (7)–(8)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model) give $S\le S_0\le2S$, with full gcd $F$ divisible by the minimal polynomial, $X=S_0-n\ln M(F)\ll Q$ and $S_0-S\le X/2$. This proves the first inequality. The [shorter width degree bound (8)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) at rate $S_0/n$ gives the rest.

Suppose for now that $D\rho=d\ln(2n)/n$ is sufficiently small. A nonzero signed word at $\alpha$ of length at most $n$ has absolute norm at most $n^d e^{nH}<p$. Therefore reduction preserves the entire binary partition. Also the discriminant of the minimal polynomial has log absolute value at most $d\ln d+2(d-1)H<\ln p$ by Hadamard on the Vandermonde matrix. The index of $\mathbb Z[\alpha]$ in the integers of $K=\mathbb Q(\alpha)$ is prime to $p$. Thus the given reduction extends to the integers of $K$ with image in $\mathbb F_p$, by clearing denominators prime to $p$.

For any nontorsion unit $u$ in $K$ of log measure $\le 1/100$ its image has order at least $b$. Indeed for $1\le i<b$,

~~~math
               \ln |N_{\mathbb Q(u)/\mathbb Q}(u^i-1)|
                         \le d\ln 2+i/100<\ln p .
~~~

The same word norm estimate gives $L_n(u)=L_n(\bar u)$, where $\bar u$ is the reduction. Two more estimates used below, for any nontorsion unit $u$ and any positive integer $l$, are

~~~math
 l\min\{H(u),1/100\}\le L_l(u)\le l H(u)+(\deg u)\ln(4l).              \tag{5}
~~~

For the lower bound, if $L_l(u)/l\le (\ln2)/68$, the [Gaussian and binary bounds at the fixed cutoff](a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) give $H(u)\le L_l(u)/l$. Otherwise use $(\ln2)/68>1/100$. For the upper bound sort the readings in each real embedding into intervals of length $1/2$ and in each complex pair into squares of side $1/2$ in one embedding. The coordinate modulus is bounded by $l\max(1,|\sigma u|)^l$ and the coordinate range in each real direction has length at most this bound by taking differences. At most $4l\max(1,|\sigma u|)^l$ intervals are needed per real direction. Two distinct readings in one box would have a difference of absolute norm below one.

Write

~~~math
    K'=\mathbb Q(\alpha^q),\quad e=[K:K']\le q,\quad
    d'=[K':\mathbb Q]=d/e,\quad H'=H(\alpha^q)=qH/e .
~~~

The formula for $H'$ follows by summing over embeddings. We next treat the large values of $e$ directly.

## Large relative degree gives a smaller multiplier

Suppose $e=q$. Then $q\le d<n$ and $H'=H$, so $q$ is eligible. Write $l_i$ for the number of positions congruent to $i$ modulo $q$ among the first $n$ positions. We have

~~~math
                 S=\sum_{i=0}^{q-1} L_{l_i}(x^q).                    \tag{6}
~~~

Indeed each equality of binary sums at $x$ lifts to $\alpha$. It splits into equalities in the individual classes by linear independence of $1,\alpha,\ldots,\alpha^{q-1}$ over $K'$. Reduce again. The converse is immediate by adding the classes.

Concatenating blocks of lengths $l_i$ at $x^q$ shows $S_q\le S$. This is strict. Since $S$ is small compared with $n$, two different binary words of length $\lfloor n/2\rfloor$ have the same value at $x^q$. Trim the initial zeros of their difference, and arrange the blocks with a shortest one first. Place the first nonzero coefficient at the last position of this first block. All the remaining coefficients fit in the later blocks since the first block has length at most $n/2$. This gives equal concatenated readings with distinct first block values. Hence $S_q<S$, contradicting (1).

Next suppose $q/2<e<q$. Put $g=\gcd(e,q)$. Since $e$ cannot divide $q$ we have $g\le e/2$. Choose integers $a,t$ with $a e+tq=g$ and set

~~~math
           v=N_{K/K'}(\alpha),\qquad u=v^a(\alpha^q)^t.
~~~

Then $v^q=\alpha^{qe}$, so $u^q=\alpha^{qg}$. This is a nontorsion unit of degree at most $d/e$. Its absolute logarithmic Weil height is $gH/d$, so $H(u)\le gH/e\le H/2$. Its reduction $\bar u=x^g\omega$ with $\omega^q=1$ has order at least $b$. By (1) and (5),

~~~math
                   S\le L_n(\bar u)\le S/2+(d/e)\ln(4n).
~~~

Thus $q\ll D$ in this case and the bound $\delta_q\ll D/q$ is automatic. This is the step that removes the exceptional primes from the local estimate. The norm produces a competitor in the original field at every such degree drop.

## Counting a fiber while retaining the last independent coordinates

Take $e\le q/2$ and $H'\le1/100$. Here $S_q=L_n(\alpha^q)\ge nH'$ by (5), $q$ is eligible and $S_q\ge S$. Consider

~~~math
       B_n(\alpha^q)^q\longrightarrow B_{qn}(\alpha),\qquad
                (z_i)_{0\le i\lt q}\longmapsto\sum_{i=0}^{q-1}\alpha^i z_i .
~~~

In one fiber expose the coordinates in order up to the first $q-e$ coordinates. After fixing each prefix there are at most $|T_q|$ possible next values. Indeed subtract one completion from another, cancel the equal prefix, divide by the power of $\alpha$ at the current index and reduce. This puts the difference of the current values after reduction in $T_q$. Distinct current values remain distinct under reduction. Once these $q-e$ values are fixed the last $e$ are determined by linear independence over $K'$.

A largest fiber therefore gives, using (5),

~~~math
 \begin{aligned}
      (q-e)(S_q-\tau_q)
           &\le L_{qn}(\alpha)-e S_q
           \\ &\le qnH+d\ln(4qn)-enH'=d\ln(4qn).
 \end{aligned}                                                       \tag{7}
~~~

Retaining all $e$ independent coordinates cancels the full linear term. Here $\ln(4qn)\ll\ln(2n)$ since $q\le d/(100H)$, $d\le n$ and $H\gg(\ln(2d))^{-3}$ by the [height lower bound (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). This proves $\delta_q\ll D/q$. In particular it finishes every $q\le1/(100\rho)$ since $H'\le q\rho$.

## Large powers and the full bit length

At an arbitrary stride use the [finite-field fiber bound (5)](almost-the-entire-log-count-in-the-marked-class-at-many-prime-strides.md#the-cost-of-a-small-marked-set), proved by the same argument retaining just one last coordinate. It gives

~~~math
  (q-1)(S_q-\tau_q)\le L_{qn}(x)-S_q,\qquad
          L_{qn}(x)\le\min\{\ln p,\ qnH+d\ln(4qn)\}.                 \tag{8}
~~~

The second bound uses reduction of $\alpha$ and (5).

If $H'>1/100$, then even without eligibility we have

~~~math
                       S_q\gg\min\{n,b/H'\}.                         \tag{9}
~~~

Take $l=\min(n,\lfloor b/(4H')\rfloor)$. If $l\ge1$ the log norm bound $lH'+d'\ln(2n)<\ln p$ preserves the binary readings at $\alpha^q$ through length $l$, and (5) gives $S_q\ge l/100$. For $l=0$ use $S_q\ge\ln2$.

When $b/H'<n$, the first cutoff in (8) now gives $\delta_q\ll H'/q=H/e\le\rho$. Otherwise the second cutoff gives

~~~math
       \delta_q\ll \rho+\frac{d\ln(4qn)}{qn}\ll \rho+D/q .
~~~

For $q\le n$ use $\ln(4qn)\ll\ln(2n)$. For $q>n$ use $\ln(4qn)/q\ll\ln(2n)/n$ and $D\ll A\ll\ln(2n)$.

This proves (2) when $D\rho$ is small by (4). If $D\rho$ exceeds the chosen threshold then $A\rho$ is bounded below by an absolute constant, so the first estimate in (2) is trivial and the second is outside its stated range.

At $n=b$ and eligible $q$, the first inequality of (8) and (1) always give $\delta_q\ll1/(q\rho)$. This implies the other upper bound in (3) as well when $\rho$ or $A\rho$ is bounded below by an absolute constant. In the remaining range apply (2). Finally

~~~math
       \min\{1/\rho,A\}\ll U,\qquad
                 \min\{1/(q\rho),\rho\}\le1/\sqrt q .
~~~

For the first estimate split at $\rho=1/U$ and use $Q\le S$. This finishes Theorem 1.

## A divisor sum for the losses

Assume that both $\rho$ and $A$ are sufficiently small. By (4), $D$ is small, so the lift at $\alpha$ and (5) give

~~~math
               nH\ge S-d\ln(4n)=(1-O(D))S .
~~~

Let $m_0$ be the gcd of the positive exponents appearing in the minimal polynomial of $\alpha$. For any $q\in\mathcal I$ we have $\gcd(m_0,q)=1$. Otherwise a common divisor $j>1$ gives $[K:\mathbb Q(\alpha^j)]=j$ by polynomial substitution. The strict concatenation argument at (6) gives eligibility and $L_n(x^j)<S$, contradicting (1) at $q$ since $j\mid q$.

Apply the [exact factorization of a stride (3)](../2026-12-18/a-divisor-list-for-all-powers-of-small-log-measure.md#exact-factorization-of-a-stride) with this coprimality. There are positive integers $t,u$ and a nontorsion unit $\beta\in K'$ such that, with $f=[K':\mathbb Q(\beta)]$,

~~~math
  q=tu,\quad u\mid e,\quad u\mid 2\varphi(\mathop{\mathrm{rad}}(t)),\quad
      \beta^q=\alpha^{uq},\qquad H(\beta)=\frac{u}{ef}H .
~~~

Here $`\mathop{\mathrm{rad}}(t)`$ is the product of the distinct primes dividing $t$. Since $e<q$, $u$ is a proper divisor of $q$. If $ef/u\ge2$ the reduction of $\beta$ has order at least $b$, equals $x^u$ times a $`q`$th root of unity, and satisfies

~~~math
              L_n(\bar\beta)\le nH/2+d\ln(4n)\lt S,
~~~

again contradicting (1). Thus $f=1$ and $e=u$. In particular

~~~math
       q=et,\qquad t\ge2,\qquad e\mid 2\varphi(\mathop{\mathrm{rad}}(t)),
                   \qquad e\le2t,\qquad e\le\sqrt{2q}.                \tag{9a}
~~~

If $H'\le1/100$, then $e\le q/2$, $S_q\ge nH'=tnH\gg tS$, and (7) gives

~~~math
                      \delta_q\ll \frac{D}{qt}
                          =\frac{De}{q^2}\ll A q^{-3/2}.
~~~

If $H'>1/100$, then $q>1/(100\rho)$ and (8)–(9) give $\delta_q\ll\rho$ since $D$ is bounded. Thus $\delta_q^{\ast}=0$ in this case for $C$ sufficiently large. Finally the sum in (3a) is bounded by

~~~math
     O\left(A\sum_{t\ge2}t^{-1-\epsilon}
                 \sum_{e\mid 2\varphi(\mathop{\mathrm{rad}}(t))}
                       e^{-\epsilon}\right)=O_\epsilon(A).
~~~

Indeed the inner sum is at most the divisor count of an integer at most $2t$, hence $O_\epsilon(t^{\epsilon/2})$. This last estimate follows by bounding $v+1$ by $r^{v\epsilon/2}$ for prime powers $r^v$ with $r\ge 2^{2/\epsilon}$, allowing a fixed factor at each smaller prime. This proves (3a).

## A summable estimate at a single prime

For this section fix $p$, with the same order requirement $b$ at every width. Put

~~~math
    r_j=\min_{\mathop{\mathrm{ord}}_p x\ge b} 2^{-j} L_{2^j}(x)
~~~

including the first dyadic length above $b$ for the terminal comparison. These rates are nonincreasing by concatenation. At length $2^j\le b$, put

~~~math
  W_j=\max_{\text{minimizing }x}
   \max\left\{\max_{2\le q\le1/(100r_j)} q\delta_q,\quad
                     \sup_{q\ge2}(\delta_q-Cr_j)_+\right\}
~~~

with a sufficiently large absolute $C$ and empty maximum zero.

**Theorem 2.** If $r_{j_0}$ is sufficiently small, then uniformly in $p$,

~~~math
    \boxed{\displaystyle
        \sum_{j=j_0}^{\lfloor\log_2 b\rfloor}\frac{W_j}{j+1}
                  \ll \frac{r_{j_0}^{1/3}}{\ln(1/r_{j_0})}.}          \tag{10}
~~~

For each minimizing multiplier at each such index, (2) bounds the expression inside the outer maximum by $O(A)$. If $A\rho>c$, use the trivial bound one for the second term. At any tie we have $Q/S\le 2(1-r_{j+1}/r_j)$. Consequently

~~~math
     \frac{W_j}{j+1}
         \ll\frac{r_j^{1/3}(1-r_{j+1}/r_j)}{\ln(1/r_j)}
         \le\frac{3(r_j^{1/3}-r_{j+1}^{1/3})}{\ln(1/r_{j_0})}.
~~~

Summing proves (10). The same bound, with a constant depending on $0<\epsilon\le1$, holds with $W_j$ replaced by

~~~math
    \max_{\text{minimizing }x}
       \min\left\{1,\sum_{q\ge2}q^{1-\epsilon}\delta_q^*\right\}.
~~~

Indeed (3a) applies for small $A$ and the cutoff at one suffices otherwise. This argument keeps the same prime for every term. It requires no assumption about a limit of minima over different primes.

## All widths in almost every dyadic band

Now minimize over **both** the prime of bit length $b$ and the multiplier of order at least $b$. Denote by $s(w)$ the minimum native rate $L_w(\alpha)/w$ over nontorsion algebraic units, and put $s_j=s(2^j)$.

**Corollary.** Suppose $s_j\to0$. There is a set $\mathcal E$ with $\sum_{j\in\mathcal E}1/j<\infty$ such that as $j\to\infty$ outside $\mathcal E$, simultaneously at every length $2^j\le n<2^{j+1}$, every $b\ge n$ and every minimizing pair at these parameters,

~~~math
   \boxed{\displaystyle
      \sup_{q\ge2}\delta_q=o(1),\qquad
       \sum_{q\ge2}q^{1-\epsilon}\delta_q^*=o_\epsilon(1)
                  \quad (0<\epsilon\le1).}                            \tag{11}
~~~

In particular this holds at the original prime width $n=b$. The [two-class result at fixed prime strides](a-quantitative-descent-or-many-marked-values-at-the-original-minimum.md) gives the finer restriction on the supporting classes at those strides. Here one can let $q$ vary arbitrarily, including composites and strides for which the power has small order.

To see this use [Theorem 1 and (6)–(7) of the width comparison](the-original-prime-width-at-almost-every-dyadic-scale.md). Outside its exceptional bands of finite harmonic sum, $L_n(x)/n=s(n)$ and the entire labeled partition agrees with that at a native minimizer $\alpha$. To estimate $Q$ we need control also at length $2n$. We give the details ensuring that the lift at the chosen prime works there.

Let $h$ be a sufficiently large fixed positive integer and put $\Delta_j=s_j-s_{j+h}$ and $V_j=\ln(1/s_j)$. For each fixed $h$,

~~~math
             \sum_j\frac{1}{j}
              \left(\frac{j\Delta_j}{s_j^{2/3}V_j}\right)<\infty       \tag{12}
~~~

where the sum starts sufficiently late. Indeed $\Delta_j/s_j^{2/3}\le3(s_j^{1/3}-s_{j+h}^{1/3})$ and $V_j$ is eventually at least one. Outside a further set of finite harmonic sum the parenthesized quantity tends to zero. For example, for each $k\ge1$ discard indices beyond a sufficiently large cutoff where the quantity exceeds $1/k$, making their harmonic sum at most $2^{-k}$. The [ordinary lower bound](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives $s_j\gg j^{-3}$.

For a direct comparison of the rates, (6) of the width comparison gives $s(n)\le s_{j+1}+O(\Delta_j)$. Apply (7) there to the native minimizer at $n$ and take $h$ at least the shift in that estimate, to obtain $s(n)\ge s_{j+h}$. To control the relative size of $\Delta_j$ we can enlarge the exceptional set by the indices with $\Delta_j>s_j/2$. There are $O_h(\ln J)$ such indices through $J$, since $\sum_{j\le J}\ln(s_j/s_{j+h})\ll_h\ln J$ by the ordinary lower bound. Their harmonic sum is finite. Hence $\rho=s(n)\asymp s_j$.

Use now the [modular lift and estimate (10)](the-original-prime-width-at-almost-every-dyadic-scale.md#a-modular-improvement-must-be-small) at the chosen pair. It provides a nontorsion unit $\beta$ reducing to $x$ with

~~~math
    L_n(\beta)/n\ll s_j,\qquad
           (\deg\beta)\ln(2n)\ll n j\Delta_j s_j^{1/3}/V_j=o(n s_j)
~~~

by (12) off the discarded set. Its log measure is $O(s_j)$ by (5). The word norm bound thus preserves every comparison up to length $2n$ at this same reduction. Since $L_{2n}(\beta)/(2n)\le L_n(\beta)/n$ is small, (7) of the width comparison at length $2n$ bounds this rate below by $s_{j+h}$ if $h$ is taken at least one larger than the fixed shift there. We conclude

~~~math
    Q/n\le 2(s(n)-s_{j+h})\ll\Delta_j,\qquad
         A\ll j\Delta_j s_j^{-2/3}/V_j=o(1).
~~~

Apply (2) and (3a) for all $q$, using minimality to obtain (1). This proves (11).

The estimates still allow all the marked log counts to have vanishing rate per site. They give no positive lower bound for the limiting minimum rate.
