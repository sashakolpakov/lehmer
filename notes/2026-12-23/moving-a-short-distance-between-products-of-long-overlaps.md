# Moving a short distance between products of long overlaps

## A sufficient percentage tending to zero

We use the [two-product comparison for adjacent blocks](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md). Shortening the range of block lengths removes the fixed percentage from its sufficient condition. Every block in the comparison still has at least the original length. The new baseline is a ratio of two further products in the same prime cycle.

For each integer $n$ minimize the number of ordinary binary readings on the first $n$ powers over primes of $n^3$ bits and multipliers $x$ of order at least $n^3$. Write $r(n)$ for the minimum log count divided by $n$. At a winning pair set

~~~math
 A_v=\sum_{j=0}^{v-1}\{0,x^j\},\qquad S_v=\ln|A_v|,\qquad
      s=r(n),\quad S=S_n=ns .
~~~

At this same input write

~~~math
 \begin{aligned}
    D(a,b)&=\left(x^{-a}(A_a-A_a)\cap(A_b-A_b)\right)\setminus\{0\},
    \\ C(a,k)&=\prod_{c=1}^{k-1} D(a,ca).
 \end{aligned}
~~~

Products are sets of distinct nonzero residues obtained by independent choices in their factors. All logs are natural.

Put $N=2^i$, $`s_i=r(N)`$. Fix a sufficiently small absolute $\gamma>0$. Use the least power of two $`L=L_i`$ at least $`s_i^{-\gamma}`$ capped at $N$. On each dyadic interval take

~~~math
                h=N/L,\qquad n=N+jh\qquad(0\le j\lt L).
~~~

Use a fresh winner at every such $n$. Fix a real $A\ge2$ and choose $\beta>0$ sufficiently small depending on $A,\gamma$. Define

~~~math
    l=n/h,\qquad M=\lfloor l s^\beta\rfloor,\qquad
       q=l/M,\qquad b=n+Mh,\qquad k=l+M .
~~~

For $i$ sufficiently large and $`s_i`$ sufficiently small we have $M\ge1$, $`q\asymp s_i^{-\beta}`$ and all sets below are nonempty. In particular $b=(1+1/q)n$. Form

~~~math
    U=\prod_{t=1}^M D(n,n+th),\qquad
    V=\prod_{t=1}^M D(n+h,n+(t-1)h),\qquad
    H=\frac1l\ln\frac{|C(n,k)|}{|C(b,l)|}.
~~~

For $t=1$ this comparison merely swaps two lengths. The range of all $M$ comparisons ends at a relative distance $1/q$ from $n$.

**Theorem.** Fix any $\epsilon>0$. Uniform exponential growth follows if, at all sufficiently late stages with sufficiently small $`s_i`$, one can select winners for which

~~~math
   \boxed{\displaystyle
       \ln\frac{|V|}{|U|}\ge
          \left(1-\frac{1}{(q+1)\ln(1+1/q)}
                         +\epsilon q^{-A}\right) H.}                \tag{1}
~~~

Here $`y_+=\max(y,0)`$. In particular it suffices that

~~~math
      \boxed{\displaystyle
             \frac{|V|}{|U|}\ge
            \left(\frac{|C(n,k)|}{|C(b,l)|}\right)^{1/(2ql)}.}     \tag{2}
~~~

Indeed the first two terms of the coefficient in (1) have expansion $1/(2q)-5/(12q^2)+O(q^{-3})$. Use $A=2$ and $\epsilon=1/4$ when $H\ge0$. When $`H<0`$, (2) gives $`W_n=0`$ in the averaged test below. Thus the sufficient percentage relative to a positive $H$ is $1/(2q)$, which tends to zero if uniform growth fails. The baseline changes as well as the percentage. We do not prove either comparison.

For an averaged version put

~~~math
  W_n=\frac{(H+\ln|U|-\ln|V|)_+}{M(1+h/n)S},\qquad
  T_n=\frac{H_+}{M(1+h/n)S},\qquad
  \lambda(q)=1-\frac1{(q+1)\ln(1+1/q)}+\epsilon q^{-A}.
~~~

We prove that under failure, for every sufficiently large starting stage $I$ and any choices of winners,

~~~math
 \boxed{\displaystyle
   \limsup_{J\to\infty}
    \sum_{i=I}^J\sum_{j=0}^{L_i-1} q^A\big(W_n-(1-\lambda(q))T_n\big)
       =+\infty .}                                                     \tag{3}
~~~

Thus a bounded upper estimate for these partial sums suffices. In particular (1) would make each summand nonpositive since $`0<\lambda(q)<1`$ on the tail.

## Precision for longer blocks

We record the uniformity required for the longer products. Write $`Z=2S-S_{2n}`$ and $`Z(a,b)=S_a+S_b-S_{a+b}`$. The [ordinary estimates (5)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#growth-of-each-factor-under-addition) supply a winning algebraic unit of degree $d$ and log Mahler measure at most $s$, reducing to $x$. For an absolute $\rho>0$ put $E=s^\rho Z$. Then

~~~math
    d\ll E,\qquad 0< Z\le2n(s-r(2n)),\qquad
                \ln|u A_n|\le S+O(E\ln(2u))\quad(u\ge1).
~~~

This holds before and after reduction. The integers $u$ here count summands. For all $n\le v\le 8Ln$ we have

~~~math
                  \ln |u A_v|\le S_v+O(L E\ln(2u)).                    \tag{4}
~~~

To see this, cover the positions by at most $8L+1$ intervals of length $n$ contained in the word. Each corresponding block $B$ is an additive summand of $`A_v`$, including the block shifted to end at the last position. Starting with $`A_v`$, successively add $u B$ for every block. This covers $`u A_v`$. At each step the current set has the form $B+C$. Choose disjoint translates $B+c$ with $c\in C$, maximal under inclusion of the family. There are at most $`|B+C|/|B|`$ of them, and their translating elements plus $B-B$ cover $C$. Thus $(u+1)B+C$ has size at most $`|B+C|\,|(u+3)B|/|B|`$ by central symmetry. This proves (4).

For any $1\le t\le 4L$ pairs $`a_j,b_j\ge n`$ with $`a_j+b_j\le 8Ln`$,

~~~math
 \ln\left|\prod_{j=1}^t D(a_j,b_j)\right|
    =\sum_{j=1}^t Z(a_j,b_j)+O(tR),\qquad
              R=(LE+\sqrt n)\ln(2L).                                  \tag{5}
~~~

Here are the checks for extending the [adjacent product estimate (7)–(8)](two-products-of-adjacent-block-overlaps-and-the-abel-sum.md#multiplication-and-the-cancellation-of-the-interior-terms). All individual binary and difference tests lift since the log norms of nonzero differences are at most $`d\ln(32Ln)+8Lns<\ln p`$ at the chosen prime $p$. Each element of the lifted overlap is integral with all conjugates bounded by $8Ln$ by using either side of the boundary. Product equalities lift since $`d(\ln2+4L\ln(8Ln))<\ln p`$. Both comparisons use $d\le n$ and $L\le n$. Each overlap contains $D(n,n)$, which is nonempty since $Z>0$.

For each pair the second coordinates in a largest decomposition fiber have log count at least $`Z(a_j,b_j)`$, and their differences lie in $`D(a_j,b_j)\cup\{0\}`$. The latter set has log size at most $`Z(a_j,b_j)+O(LE)`$ by (4), adding the opposite shifted differences to a chosen representative of each output as in the cited proof. Thus the [distance estimate (3)](products-in-the-overlap-of-two-binary-blocks.md#a-distance-estimate-for-a-difference) selects nonzero differences with common bins at the archimedean places and prime ideals of norm at most $\sqrt d$, at log cost $O(LE)$ per factor. If the zero bin has maximal mass the log count required is itself $O(LE)$ and any nonzero singleton works. The larger prime ideal factors of one product have total multiplicity at most $2td\ln(8Ln)/\ln d\ll t(d+\sqrt n)$, separating $d\ge n^{1/4}$ from $`2\le d<n^{1/4}`$. Distribute them to the $t$ places, then use the [unit packing bound](products-in-the-overlap-of-two-binary-blocks.md#counting-factorizations) of $5^d$ choices per place. This proves (5).

Since $kn=lb$ and $k/l=1+1/q$, telescoping (5) in $C(n,k)$ and $C(b,l)$ gives

~~~math
       H=(1+1/q)S-S_b+O(R).
~~~

In the other two products the total lengths agree term by term. Consequently

~~~math
 \begin{aligned}
       \ln|U|-\ln|V|&=M(S-S_{n+h})+S_b-S+O(MR),
       \\ W_n&=\left(1-\frac{S_{n+h}}{(1+h/n)S}\right)_+
                                      +O(R/S),
       \\ T_n&\le(q+1)\frac h{n+h}
                  \left(\ln\frac{r(n)}{r(b)}\right)_+ + O(R/S).
 \end{aligned}                                                         \tag{6}
~~~

The last inequality uses $`S_b\ge b r(b)`$ by the lift to units and $1-y\le-\ln y$ for $y>0$. The denominator in $`W_n`$ is exact because $M+1/q=M(1+h/n)$.

## From the mesh to a moving average

Assume failure, so the [unit criterion](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) gives $`s_i\downarrow0`$ eventually. We work from a sufficiently large $I$ on. Use the [concave majorant and estimates (6)–(8)](summing-the-loss-on-shortening-a-minimizing-word.md#a-concave-upper-bound-for-the-minimum). They give a positive nondecreasing concave function $G$ with $g(v)=G(v)/v$ nonincreasing, and an absolute $\delta>0$. We use

~~~math
 \begin{aligned}
    e(m)&=\ln\frac{g(m)}{r(m)},\qquad
    P_i=\sup_{N\le m\le4N}r(m)^\delta\frac{r(m)-r(2m)}{r(m)},\qquad
    B_i=\ln\frac{g(N)}{g(2N)},
    \\ 0&\le e(m)\ll P_i\quad (N\le m\le4N),\qquad
          \sum_{i\ge I}\big(s_i^{-a}P_i+s_i^c B_i\big)<\infty
               \quad (0\le a<\delta,\ c>0).
 \end{aligned}                                                         \tag{7}
~~~

Here $m$ is integral in the bounds involving $r$. Also $`s_i/2\le r(m)\le2s_i`$ for $N\le m\le2N$, $`s_i\gg i^{-3}`$, and $`L_i\asymp s_i^{-\gamma}`$. The indicated smallness conditions are ensured by taking $\gamma$ small enough for the [left endpoint estimate (3)](sparse-intersections-that-recover-the-drop-in-the-minimum.md#summation-on-the-left-endpoints) and $`4\gamma<\min(\rho,\delta)`$. Choose $\beta$ so that $`(A+3)\beta<\gamma`$ and $`3A\beta<1`$.

In the log length variable $t$ put

~~~math
   t_i=i\ln2,\qquad d\mu(t)=-d\ln g(e^t),\qquad
   Q(t)=g(e^t)^{-\beta},\quad
   f(y)=\ln(1+1/y),\quad \Phi(t)=t+f(Q(t)).
~~~

The measure is nonnegative and has mass $`B_i`$ on $`[t_i,t_{i+1}]`$. Since $G$ is nondecreasing, $\mu([u,v])\le v-u$ for $u\le v$. Thus $\ln Q$ is nondecreasing with Lipschitz constant $\beta$, and

~~~math
             (1-\beta)(v-u)\le\Phi(v)-\Phi(u)\le v-u.
~~~

In particular $\Phi$ is strictly increasing. Write

~~~math
      K(y)=(1-\lambda(y))(y+1)y^A
           =y^A/f(y)-\epsilon(y+1).
~~~

For large enough $y$ this is positive. We claim, with errors bounded independently of the last stage $J$,

~~~math
 \begin{aligned}
    \sum_{i=I}^J\sum_j q^A W_n
       &= \int_{t_I}^{t_{J+1}} Q(u)^A\,d\mu(u)+O(1),
    \\ \sum_{i=I}^J\sum_j q^A(1-\lambda(q)) T_n
       &\le\int_{t_I}^{t_{J+1}}
                 K(Q(t))\,\mu([t,\Phi(t)])\,dt+O(1).
 \end{aligned}                                                         \tag{8}
~~~

### Checking the cumulative errors

Put $`Q_i=s_i^{-\beta}`$. At a mesh point $n$ and throughout its interval $\ln n\le t\le\ln(n+h)$,

~~~math
   q\asymp Q(t)\asymp Q_i,\qquad
         |\ln(q/Q(t))|\ll P_i+Q_i/L,\qquad
         |\ln b-\Phi(t)|\ll P_i+1/L.                                  \tag{9}
~~~

Indeed the floor in $M$ costs $`O(Q_i/L)`$ relatively, and (7) and the Lipschitz estimate control the other changes. The log derivative $d f(y)/d\ln y=-1/(y+1)$ saves the factor $`Q_i`$ on the floor error in the last comparison.

First, all $R/S$ errors in (6) sum absolutely after weighting. The $\sqrt n$ term gives an exponentially convergent series by the polynomial bound on $`1/s_i`$. The remaining error per stage is at most

~~~math
        C s_i^{\rho-3\gamma-A\beta}
              \sup_{N\le m\le2N}\frac{r(m)-r(2m)}{r(m)},
~~~

using $`L^2\ln(2L)\ll s_i^{-3\gamma}`$. This sums by (7), since the exponent is positive.

For the first line of (8), replacing the positive part in the formula for $`W_n`$ by $\ln(r(n)/r(n+h))$ incurs total unweighted absolute error $`O(s_{I'}^\gamma)`$ on every tail starting at $I'\ge I$. This is the cited left endpoint estimate with mesh exponent $\gamma$. Its proof applies verbatim since $`S_{n+h}`$ lies between the winning log count at $n+h$ and $`\ln|A_n+x^h A_n|`$, the upper and lower comparisons used there. Weighting by $`O(Q_i^A)`$ still gives absolute convergence. Indeed group the stages by dyadic ranges of $`s_i`$ and use $\gamma>A\beta$ on the tail from the first index in each range. Replacing $\ln(r(n)/r(n+h))$ by $\mu([\ln n,\ln(n+h)])$ costs $`O(LQ_i^A P_i)`$ per stage by (7). Replacing the weight by $Q(t)^A$ then costs $`O(Q_i^A(P_i+Q_i/L) B_i)`$ by (9). Both errors sum by (7). This proves the first line.

For the second line of (8) replace the positive part of the log ratio in (6) by $\mu([\ln n,\ln b])$, at cost $`O(P_i)`$ inside that part. Its coefficient after weighting is $K(q)h/(n+h)$, with $`K(q)\ll Q_i^{A+1}`$, so the errors sum. Since $h/(n+h)\le\ln((n+h)/n)$, integrate this upper bound with constant integrand on each mesh interval in log length. By (9) and $`y|K'(y)|\ll y^{A+1}`$, inserting $K(Q(t))$ instead of $K(q)$ costs at most

~~~math
                   C Q_i^{A+1}(P_i+Q_i/L)(B_i+B_{i+1})
~~~

per stage. Finally the intervals $[\ln n,\ln b]$ and $[t,\Phi(t)]$ differ only within $`O(P_i+1/L)`$ of $t$ or $\Phi(t)$. For any fixed $u$ the set of $t$ where this affects membership has length $`O(P_i+1/L)`$ by the lower Lipschitz bound. Both intervals lie in $`[t_i,t_{i+2}]`$. Integrating in $u$ against $\mu$ first therefore bounds the last error by

~~~math
                    C Q_i^{A+1}(P_i+1/L)(B_i+B_{i+1}).
~~~

These costs sum by (7), since $`(A+2)\beta<\gamma`$ and $`s_i\le 2s_{i+1}`$. This proves (8).

## A pointwise bound for the moving average

Fix $`u\ge\Phi(t_I)`$ and take $w=\Phi^{-1}(u)$. Write $a=Q(w)$ and $b'=Q(u)$. Then

~~~math
     u-w=f(a),\qquad 1\le b'/a\le e^{\beta f(a)}=1+O(1/a).
~~~

We claim for all sufficiently large $a$ that

~~~math
         \boxed{\displaystyle
       \int_w^u \frac{Q(t)^A}{f(Q(t))}\,dt\le Q(u)^A .}               \tag{10}
~~~

The function $y\mapsto yG(1/y)$ is concave for $y>0$. Indeed for $`y=\theta y_1+(1-\theta)y_2`$, apply concavity of $G$ at $1/y$ with weights $`\theta y_1/y`$ and $`(1-\theta)y_2/y`$. Since $v\mapsto v^{-\beta}$ is convex and decreasing, $Q(t)$ is a convex function of $e^{-t}$. Its chord gives

~~~math
         Q(t)-a\le (b'-a)\frac{1-e^{-(t-w)}}{1-e^{-(u-w)}}
            \le (b'-a)(1+O(1/a))\frac{t-w}{u-w}
                      \quad(w\le t\le u).
~~~

For $F(y)=y^A/f(y)$ we have

~~~math
       0\lt F'(y)\le (A+1)y^{A-1}/f(y)
~~~

because $(y+1)f(y)\ge1$. Consequently the left side of (10) is at most

~~~math
       a^A+\left(\frac{A+1}{2}+O_A(1/a)\right)a^{A-1}(b'-a)
                   \le (b')^A .
~~~

The last step uses $`(A+1)/2<A`$ and convexity of $y^A$. This proves (10). Moreover

~~~math
         \int_w^u (Q(t)+1)\,dt\ge(a+1)f(a)\ge1 .
~~~

Thus integrating $K(Q(t))$ over any subset of $[w,u]$ gives at most $Q(u)^A-\epsilon$, since $K$ is nonnegative here.

Interchange the integrals in (8). For each $`u\ge\Phi(t_I)`$, the contributing times $t$ are in $[\Phi^{-1}(u),u]$. The initial piece below $`\Phi(t_I)`$ has bounded cost depending on $I$. The portion beyond $`t_{J+1}`$ contributes $`O(Q_{J+1}^A B_{J+1})`$ since $`\Phi(t_{J+1})\le t_{J+2}`$ and $`Q(t)\asymp Q_{J+1}`$ on this last stage. Hence

~~~math
 \sum_{i=I}^J\sum_j q^A\big(W_n-(1-\lambda(q))T_n\big)
       \ge\epsilon\ln\frac{g(2^I)}{g(2^{J+1})}
                       -O(1+Q_{J+1}^A B_{J+1}).
~~~

The logarithm diverges under failure. Along an unbounded sequence of $J$ the final error is bounded, since $`\sum_{i=I}^m B_i=O_I(\ln m)`$ by the degree bound and $`Q_i^A\ll i^{3A\beta}`$ with $`3A\beta<1`$. This proves (3).
