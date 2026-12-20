# Covering the quotient by repeated binary masks

At a power-of-two stride $q$, suppose the ordinary binary log count per digit is $R$ and put $s=qR$. The [sparse-mask estimate](packing-binary-sums-on-many-residue-classes-of-one-stride.md#averaging-the-loss-over-all-covolume-thresholds) keeps almost every bit on $m=o(s)$ random residue classes when $s\to\infty$. Here we prove the complementary result. When $m/s\to\infty$, these repeated masks recover almost the entire log size of the quotient, both for support and for Shannon entropy. The same lower bounds hold for a random extension of **any** starting mask.

For support we count the cost of reusing positions one bit at a time. All these costs together are at most the log size already attained, even if the mask contains many whole progressions.

## Setting and estimates

Use the [finite inputs and good lengths](packing-binary-sums-on-many-residue-classes-of-one-stride.md#the-finite-statement) for packing translates. Thus $p$ has $n$ bits, $x$ has order at least $n$, $A_j$ is the binary sumset on the first $j$ powers of $x$, $A=A_n$, $R=(\ln|A|)/n$, and $D=\lfloor n^{1/3}\rfloor$. Assume $\ln|A_D|\le D(\ln2)/128$ and $1\le q\le(\ln n)^5$ with $d_D(x^q)=d_D(x)<\infty$ as defined there. Put

~~~math
 B_q=\left\lfloor\frac{\ln p-\ln|A|-n^{2/5}}{qR}\right\rfloor,
 \quad \left\lceil\frac{n}{2q}\right\rceil\le b\le B_q,\quad
 N=qb,\qquad s=qR\ge8,\qquad S=bs .
~~~

Omit the same at most $D$ exceptional lengths $b$ as in the [single progression estimate](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#a-finite-quotient-detecting-any-overlap). With the unit $\beta$ of degree $d<D$ there, put

~~~math
            G=\mathbb Z[\beta]/(\beta^N-2)\mathbb Z[\beta],
            \qquad \mathcal E=C_0d(\ln n)^4 .
~~~

Here $C_0$ is a sufficiently large absolute constant. Uniformly, $\mathcal E=o(S)$ by $N\ge n/2$ and $R\gg(\ln n)^{-3}$. For a residue $0\le a<q$ let $B_a'$ be the binary sums in $G$ on the $b$ powers $\beta^{a+qi}$, $0\le i<b$. For a mask $E\subseteq\mathbb Z/q\mathbb Z$ put

~~~math
    X_E=\sum_{a\in E}B_a',\qquad f(E)=\ln |X_E|,\qquad
    H(E)=\text{entropy in nats of the fair independent bit reading in }G .
~~~

Use $`X_\varnothing=\{0\}`$. Write $P_E$ for the largest number of disjoint translates of $(x^N-2)A$ by the corresponding binary sums at $x$.

**Theorem.** For every mask,

~~~math
       H(E)\le f(E)\le\ln P_E\le f(E)+\mathcal E,\qquad
       \ln P_E,\ \ln|G|\le S+\mathcal E .                            \tag{1}
~~~

Let $E$ be uniform among the $m$-element sets, $1\le m\le q$. For every divisor $h$ of $q$ with $h\ge68s/\ln2$,

~~~math
 \boxed{\displaystyle
   \mathbb E f(E)\ge
    \frac{S-\mathcal E}{1+h/q}
       \left(1-\left(1-\frac1h-\frac1q\right)^m\right).}              \tag{2}
~~~

For every divisor $h$ of $q$,

~~~math
 \boxed{\displaystyle
   \mathbb E H(E)\ge
      \big(S(1-C e^{-2h/(\mathrm e s)})-\mathcal E\big)
                   \left(1-\left(1-\frac1h\right)^m\right).}         \tag{3}
~~~

Both bounds hold when starting with any prescribed set and adjoining $m$ further residues uniformly without replacement, provided there are $m$ available. The two estimates may use different divisors.

For $q$ a power of two these imply

~~~math
 \begin{aligned}
   \mathbb E f(E)&\ge
       S\left(1-C\min\{R+e^{-c m/s},\, e^{-c\sqrt{m/s}}\}\right)
                           -\mathcal E ,
   \\ \mathbb E H(E)&\ge
       S\left(1-C e^{-c\sqrt{m/s}}\right)-\mathcal E .
 \end{aligned}                                                       \tag{4}
~~~

All constants are absolute. In particular for $m/s\to\infty$ the log packing count and the entropy both equal $(1+o(1))S$ with probability tending to one, by Markov applied to their deficits from $S+\mathcal E$. They can do so even at $m=o(q)$ if $R\to0$. These statements concern logarithms. They do not imply coverage of a fixed fraction of $G$.

## The cost of reduction and the complete cosets

Write $H_0=\ln M(\beta)$. The [unit and degree comparison (7)](disjoint-translates-of-the-whole-binary-set-at-a-fixed-integer-weight.md#recovering-the-unit-and-its-rate) gives

~~~math
         H_0\le R\le H_0+O(d\ln n/n),\quad
         N\ll n(\ln n)^3,\quad
         \mathbb Q(\beta^q)=\mathbb Q(\beta).
~~~

In particular $NH_0=S+O(d(\ln n)^4)$. At every good $b$ and each conjugate $\alpha$ of $\beta$ we have

~~~math
        |\alpha^N-2|\ge\frac{\max(1,|\alpha|)^N}{40 B_q}.
~~~

Indeed if $|\alpha|^N>4$ use the triangle inequality. Otherwise use the exclusion of a distance less than $1/(10B_q)$ from two for the modulus of the power. The norm of $\beta^N-2$ is $|G|$ in absolute value and is at most $3^d e^{NH_0}$.

Take one class in $G$ and fix one representative $y_0$ from the distinct binary readings at $\beta$ of width $N$. For every other reading $y$ in that class,

~~~math
          (y-y_0)/(\beta^N-2)\in\mathbb Z[\beta]
~~~

has absolute values at most $40 N B_q$ at every embedding. Distinct such elements have distance at least one in the maximum norm on the embedding space, by the nonzero integer norm of their difference. Disjoint balls of radius $1/2$ in real dimension $d$ bound their number, including zero, by $(1+80NB_q)^d$. Thus reduction to $G$ loses at most $O(d\ln n)$ in log support or Shannon entropy for **any law** on the original words. The entropy statement follows by conditioning on the class.

Meeting translates in the prime cycle give equal readings in $G$ by the [overlap lift](packing-binary-sums-on-many-residue-classes-of-one-stride.md#the-lattice-problem). This gives the lower packing bound in (1). Distinct translates require distinct readings at $\beta$, since reduction sends $\beta$ to $x$. The fiber bound gives the upper comparison with $f(E)$. The upper bound by $S+\mathcal E$ follows by increasing $C_0$ to include both errors.

Now let $C_h$ be **any** coset of the subgroup of size $h$ modulo $q$. Its positions form a single progression of length $bh$ and stride $q/h$. The unit $\gamma=\beta^{q/h}$ still generates the field since $\beta^q$ does. Hence $\ln M(\gamma)=qH_0/h$. The starting power is a unit and does not change any counts. If $h\ge68s/\ln2$, then $\ln M(\gamma)\le(\ln2)/68$. The [ordinary binary lower bound (10)](ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power) gives log support at least $bh\ln M(\gamma)=NH_0$ at the algebraic unit. After reduction,

~~~math
                     f(C_h)\ge S-\mathcal E .                        \tag{5}
~~~

For entropy, use the [native peak estimate (7)](../2026-12-18/what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) with all sites retained and the prescribed lower measure equal to $\ln M(\gamma)$. When $h/s$ is large this parameter is below the small fixed cap used in its proof. For bounded $h/s$ enlarge $C$ to make the following bound trivial. Shannon entropy dominates the negative log peak, so

~~~math
            H(C_h)\ge S(1-Ce^{-2h/(\mathrm e s)})-\mathcal E .        \tag{6}
~~~

We used $qH_0\le s$ and the same fiber estimate.

## A sumset inequality and the charge for occupied bits

For finite nonempty sets $X,U_1,\ldots,U_k$ in an abelian group we use the mixed Plünnecke inequality

~~~math
        \ln\left|\sum_{i=1}^k U_i\right|-\ln |X|
              \le\sum_{i=1}^k\big(\ln|X+U_i|-\ln|X|\big).           \tag{7}
~~~

Here is a proof. For a single summand $U$ choose a nonempty $Y\subseteq X$ minimizing $\kappa=|Y+U|/|Y|$. For every nonempty finite $V$, one has $|Y+U+V|\le\kappa|Y+V|$. Indeed enumerate $V$ and for each $v$ let $Y_v$ consist of the $y\in Y$ whose $y+v$ is new. The new elements from $Y+U+v$ number at most $|Y+U|-|(Y\setminus Y_v)+U|$, because every point from the removed part already occurred. This is at most $\kappa|Y_v|$. Summing proves the assertion. Iterating gives $|kU|\le |X|(|X+U|/|X|)^k$, where $kU$ denotes the sum of $k$ copies.

For different summands choose positive integers $t_i$ making $t_i |X+U_i|/|X|$ all equal. Take $U$ to be the union of $t_i$ tagged copies of each $U_i$, using distinct standard basis vectors in an auxiliary free abelian group as tags. Give $X$ tag zero. Then $|X+U|=\sum_i t_i|X+U_i|$ and $|kU|\ge(\prod_i t_i)|\sum_i U_i|$ by selecting one copy of each summand. The single-set estimate proves (7) with an additive $k\ln k$ on the right. Applying this result to Cartesian powers of the sets, dividing by the power and passing to the limit removes that term.

The key issue is that an entire progression in the target coset may already be in $E$. We split each such progression into individual bits. For any sum $X$ of a finite indexed family of two-point sets $`U_i=\{0,v_i\}`$, write $X_{-i}$ for the sum omitting bit $i$. Then

~~~math
 \boxed{\displaystyle
            \sum_i\big(\ln |X+U_i|-\ln |X|\big)\le\ln |X| .}          \tag{8}
~~~

Indeed $X$ is the union of $X_{-i}$ and $v_i+X_{-i}$. Adding $U_i$ introduces at most $|X|-|X_{-i}|$ new points, by translating that same union once more. Thus

~~~math
          \ln |X+U_i|-\ln |X|
                  \le \ln |X|-\ln |X_{-i}|.
~~~

For each sum in $X$ choose its lexicographically first binary word. On deleting any one coordinate, all the projected words are first representatives of their sums among the remaining coordinates. Otherwise replacing the remaining bits by an earlier representative, keeping the deleted bit, would contradict the original choice. Thus the number of projected words is at most $|X_{-i}|$. For $l$ coordinates, under the uniform law on the chosen words the sum of the entropies of the $l$ projections is at least $(l-1)\ln|X|$. Indeed in the chain rule each original term occurs $l-1$ times, possibly increased by omission of a conditioning coordinate. This gives (8), including repeated or zero generators.

## One new residue at a time

For a current mask $E$ write $`\Delta_a f(E)=f(E\cup\{a\})-f(E)`$ for $a\notin E$. Apply (7) with $X=X_E$. Use as summands the full progressions in $C_h\setminus E$ and the **individual bits** of the progressions in $C_h\cap E$. By (5),

~~~math
 S-\mathcal E-f(E)\le
       \sum_{a\in C_h\setminus E}\Delta_a f(E)
       +\sum_{i\text{ in occupied progressions of } C_h}
                        (\ln|X_E+U_i|-f(E)).
~~~

Sum over the $q/h$ cosets. All occupied bits together cost at most $f(E)$ by (8). Thus

~~~math
       \sum_{a\notin E}\Delta_a f(E)
             \ge \frac qh(S-\mathcal E-f(E))-f(E).                  \tag{9}
~~~

Let $T_h=(S-\mathcal E)/(1+h/q)$ and $\lambda=1/h+1/q$. The conditional expected gain on choosing one uniformly random unused residue is at least $\lambda(T_h-f(E))$. Indeed the gains are nonnegative, so we can divide their sum by $q$ even when the right side of (9) is negative. If $f(E)<T_h$, at least one available residue therefore gains this much. Since no gain exceeds $b\ln2$, at least a fraction

~~~math
                  \frac{\lambda(T_h-f(E))}{2b\ln2}
~~~

of the available residues gain at least half this much. Iterating the conditional expectation gives (2), since $0<\lambda\le1$ and the initial log count is nonnegative.

Entropy has a simpler marginal bound. For independent row readings, $H(E)$ is increasing and submodular. In fact the increment on adding row $a$ is the information its reading supplies about the new total. Adding other independent rows supplies extra independent noise to that total and cannot increase the information. Thus the sum of the increments on $C_h\setminus E$ is at least $H(E\cup C_h)-H(E)\ge H(C_h)-H(E)$. Summing over cosets gives the conditional mean increment at least

~~~math
         \frac1h\big(S(1-Ce^{-2h/(\mathrm e s)})-\mathcal E-H(E)\big).
~~~

Iteration proves (3).

## The range of dense masks

Suppose $q$ is a power of two. In (2) take the smallest dyadic divisor at least $68s/\ln2$. It exists since $R\le(\ln2)/128+o(1)$ by the short-prefix hypothesis and the unit comparison. This divisor is $O(s)$, so $h/q=O(R)$ and the geometric term is at most $e^{-c m/s}$. The error from occupied bits is therefore $O(R)$ uniformly in the number of rounds. In (3) when $m\ge s$, take the smallest dyadic divisor at least $\sqrt{ms}$, which is at most $2\sqrt{ms}$. For $m<s$ the claim in (4) is trivial after increasing $C$. This proves (4) since $f(E)\ge H(E)$.

In particular if $R\to0$ at these dyadic strides and $m/s\to\infty$, almost every such mask covers $\exp((1+o(1))S)$ quotient elements. For every fixed $0<\epsilon<1/2$, sufficiently small $R$ and sufficiently large $n$, a sufficiently large constant multiple of $s$ random choices suffices to recover $(1-\epsilon)S$ in log packing count with probability at least $1-\epsilon$. Conversely $m\ge(1-\epsilon)s/\ln2$ is necessary by counting the input bits.

There is a deterministic version. At each step an adversary may withhold up to a fraction $c\epsilon$ of the **unused** residues after seeing the choices so far. Provided $R\le c\epsilon$ and $n$ is sufficiently large depending on $\epsilon$, one can still reach $f(E)\ge(1-\epsilon)S$ within $O(s\ln(2/\epsilon))$ choices. Indeed the divisor used in (2) gives $T_h\ge(1-\epsilon/2)S$. Until the target is met, the fraction of choices gaining at least $\lambda(T_h-f(E))/2$ is at least a constant times $\epsilon$ by (9) and $\lambda\gg 1/s$. Choose $c$ small enough that some such residue is available. Each choice multiplies the remaining deficit from $T_h$ by at most $1-\lambda/2$. The full set exceeds the target by (5), so the procedure cannot run out of residues before reaching it.

The scale of this transition is proportional to $qR$. The estimates do not give a positive lower bound on $R$.
