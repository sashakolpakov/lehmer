# The number of consecutive shifts covered at the counting limit

At a family of dyadic scales in the [first collision test](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#one-alphabet-and-two-lengths), take the measured lengths $`r_k`$ with any choices of maximizers. Write

~~~math
       k_t=2^t,\qquad K=2^T,\qquad
       a_t=r_{k_t}/k_t,\qquad
       A_I=\sum_{t\in I}a_t,\qquad D_I=K A_I .
~~~

Use a sufficiently large absolute starting index $`t_0`$, and any subset $I$ of $`[t_0,T]`$. Thus $`D_I`$ is an integer. The following result puts all the tests at a **single new prime**, with one alphabet and one list of multipliers. The dimensions that can be covered by consecutive shifts of a scalar sequence have a sharp threshold, simultaneously for all subsets of the list.

## The dimension threshold

**Theorem.** For each such finite list there are arbitrarily large primes $p$ and multipliers $`y_t`$ of order greater than $p^{1/3}$ in $`\mathbb F_p^\times`$, constructed below. Use

~~~math
  L=\ln p,\qquad
  B=2^{\lfloor(\log_2 p)/(K+1/(2T))\rfloor},\qquad
  \delta=\frac1{16TK}.
~~~

Draw one list of independent uniform $`\lambda_t\in\mathbb F_p^\times`$. For every $I$ form the scalar sequence

~~~math
                  z_j=\sum_{t\in I}\lambda_t y_t^j .
~~~

Read a word with digits $0,\ldots,B-1$ at $h$ shifts of this sequence. Its image set at length $m$ is

~~~math
 \mathcal M_m=\left\{
     \left(\sum_{j=0}^{m-1} v_j z_{j+b+es}\right)_{0\le s\lt h}
       : 0\le v_j\lt B,\ v_j\in\mathbb Z\right\}\subseteq\mathbb F_p^h .
~~~

With probability at least $1-p^{-\delta}$ all the following statements hold simultaneously for every $I$, every $1\le h\le T$ and every integer pair $`|b|,|e|\le p^{\delta/4}`$ with $e\ne0$. In particular $b=0,e=1$ uses consecutive shifts.

* If $`h\lt A_I`$, the **first** full coverage occurs at $m=hK+1$. This is the first length allowed by counting words.
* If $`h\ge A_I`$, there is no full coverage even through $m=\lfloor\sqrt L\rfloor$. This holds for every coefficient list, including arbitrary linear combinations of the readings in place of the shifted ones.
* Uniformly for $0\le m\le\sqrt L$, the logarithmic count satisfies

~~~math
   \ln|\mathcal M_m|
       =\min\{hL,\ m\ln B,\ D_I\ln B\}+O_T(1+m+\ln(1+m)).
                                                                    \tag{1}
~~~

  In the initial range $`m\le\min(hK,D_I)`$ at least $(1-p^{-\delta})B^m$ distinct outputs occur. Before taking the scalar mixtures the joint readings at all $`y_t`$ for $t\in I$ have last injective length **exactly** $`D_I`$.

Thus the largest dimension covered at its counting limit is $`\max(0,\lceil A_I\rceil-1)`$. Higher dimensions than $T$ are impossible because the entire map factors through at most $T$ field coordinates. Even at an integer value of $`A_I`$ the threshold is strict. For example, if $s$ of the scales have $`a_t\ge\gamma`$ and $s\gamma>h$, just those scales give full coverage at the first possible length in dimension $h$. Each one individually still misses residues through $\lfloor\sqrt L\rfloor$.

## Aligning the degrees

For each $t$ use the polynomial $`P_t`$ from the [exact rank calculation](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#why-the-first-collision-recovers-the-rank-exactly) at $`k=k_t`$. Its degree is $`d_t=r_{k_t}\lt k_t`$ and a root $`\alpha_t`$ is a nontorsion algebraic unit. Put $`H_t=\ln M(P_t)`$. We need two consequences of the [comparison with the envelope](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#comparing-neighboring-indices),

~~~math
      0\lt H_t\le0.34,\qquad
      W(k_t)-O(k_t^{-6})\le (1-d_t/k_t)/H_t\le W(k_t),
      \qquad W(k_t)>3 .
~~~

First, since the degree is a strict record, every nonzero power of $`\alpha_t`$ has degree $`d_t`$ by [relative norm descent](../2026-12-22/the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Second, no unit of degree at most $`d_t`$ can have positive log measure at most $`H_t/2`$. It would at least double the displayed trial in $`W(k_t)`$. This also holds against a competitor of the same degree.

Set $`u_t=K/k_t`$ and choose any $`\beta_t`$ with $`\beta_t^{u_t}=\alpha_t`$. Then

~~~math
          Q_t(X)=P_t(X^{u_t})
              \text{ is irreducible of degree }u_t d_t,\qquad
          \ln M(Q_t)=H_t.                                           \tag{2}
~~~

Indeed, in the successive square-root tower over $`F=\mathbb Q(\alpha_t)`$ suppose the first failure to double occurs after a full extension of degree $v$, where $v$ is a power of two, possibly one. The element $\gamma$ at the full step has minimal polynomial $`X^v-\alpha_t`$ over $F$. A square root of $\gamma$ in $F(\gamma)$ would have relative norm $w\in F$ satisfying $`w^2=(-1)^{v+1}\alpha_t`$. This is a unit with positive log measure at most $`H_t/2`$, by multiplying absolute logarithmic height by its degree. This proves irreducibility, and the measure identity follows by taking all $`u_t`$-th roots.

For distinct $i,j$ the quotient of any root of $`Q_i`$ by any root of $`Q_j`$ is nontorsion. Otherwise some common positive power of the two roots agrees. Taking a further power divisible by $`u_i u_j`$ shows $`d_i=d_j`$ by degree preservation for powers of the original units. The absolute logarithmic heights of the two roots agree, so $`H_i/u_i=H_j/u_j`$. Since the $u$'s are distinct powers of two, this contradicts the second consequence above for the larger log measure. In particular all $`Q_t`$ are pairwise coprime.

## One common prime and one alphabet

For fixed $T$ take a number field $E$ containing the $`\beta_t`$, and reduce at a degree-one prime of $E$. We can arrange that every $`\beta_t`$ and every quotient $`\beta_i/\beta_j`$ for $i\ne j$ reduces to order greater than $p^{1/3}$. Indeed the [prime ideal estimate used in the realization argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) gives $`\gg_E X/\ln X`$ rational primes in $(X/2,X]$ with a degree-one prime above them, as $X$ tends to infinity with $E$ fixed. For each of the finitely many nontorsion units $\gamma$ in the list, discard prime divisors of

~~~math
             \prod_{1\le j\le X^{1/3}}
                     \mathrm{Norm}_{E/\mathbb Q}(\gamma^j-1).
~~~

Its log absolute value is $`O_{E,\gamma}(X^{2/3})`$. This leaves arbitrarily large primes. Write $`y_t`$ for the reductions of $`\beta_t`$. All later estimates use sufficiently large such primes with $T$ fixed. In particular, the $`y_t^e`$ are pairwise distinct for every indicated $e$.

Write $`\mathcal R_m`$ for the image of $`f\mapsto(f(y_t))_{t\in I}`$ on words viewed as polynomials of degree below $m$. If $f$ is a difference of words and $`f(\beta_t)\ne0`$, then for $1\le m\le\sqrt L$,

~~~math
 \ln|\mathrm{Norm}_{\mathbb Q(\beta_t)/\mathbb Q}(f(\beta_t))|
          \le u_t d_t\ln(mB)+m H_t\lt L.                               \tag{3}
~~~

Indeed $`u_t d_t\le K-1`$ and $\ln B\le L/(K+1/(2T))$. Consequently a modular collision is precisely divisibility of the difference by $`\prod_{t\in I} Q_t`$. This product has degree $`D_I`$ and coefficient magnitudes at most $`2^{D_I}\exp(\sum_{t\in I} H_t)\lt B`$. Splitting its coefficients into positive and negative parts gives the collision at length $`D_I+1`$, proving the injective-length assertion.

For $1\le m\le\sqrt L$ the joint count satisfies

~~~math
                \ln|\mathcal R_m|
              \le D_I\ln B+D_I\ln(Cm)+m\sum_{t\in I} H_t              \tag{4}
~~~

with an absolute $C$. For each $t$ use the embeddings of $`\beta_t`$. At an embedding $\sigma$ the readings are bounded by $`mB\max(1,|\sigma\beta_t|)^m`$. Partition into cells of diameter less than one, using two real dimensions per complex pair. A product cell contains at most one algebraic reading by the integral norm of a nonzero difference. Multiply the resulting counts over $t$ and reduce.

For $`D_I\le hK`$ the right side of (4) is at most

~~~math
       hL-\frac{hL}{2TK+1}+O_T(\sqrt L+\ln L)\lt hL .
~~~

This proves noncoverage for every projection in the second case. Also $B^{hK}\lt p^h$, while $(B/2)^{hK+1}\ge p^{h+1/(3K)}$ for $1\le h\le T$ and large enough $p$. The last estimate follows from

~~~math
          \frac{hK+1}{K+1/(2T)}-h
                 =\frac{1-h/(2T)}{K+1/(2T)}>\frac1{3K}.
~~~

## A single list of coefficients for all the shifts

For a fixed $I,h,b,e$, two words with distinct joint readings have difference $f$ and some nonempty set $J\subseteq I$ of nonzero coordinates $`f(y_t)`$. Equality at the $h$ shifts means

~~~math
          \sum_{t\in J}\lambda_t y_t^b f(y_t)(y_t^e)^s=0
                              \qquad(0\le s\lt h).
~~~

If $`|J|\le h`$ the Vandermonde columns are independent, making equality impossible. Otherwise conditioning on all coefficients except any $h$ on $J$ determines at most one choice of those $h$. Thus the probability of a collision is at most $(p-1)^{-h}$. This bound with one random scalar per row is the reason consecutive shifts suffice.

For $`m\le\min(hK,D_I)`$ the joint map is injective. The expected number of ordered colliding pairs of distinct words divided by $B^m$ is at most

~~~math
       B^m(p-1)^{-h}\le 2p^{-1/(2TK+1)}\le 2p^{-5\delta}.
~~~

Each missing distinct output relative to $B^m$ costs at least one such pair. Markov's inequality gives the initial-range assertion except with probability at most $2p^{-4\delta}$.

Now suppose $`D_I>hK`$. At length $hK+1$ restrict to the alphabet $0,\ldots,B/2-1$ and write $M=(B/2)^{hK+1}$. The joint readings are still distinct. Let $`C_\lambda`$ be the collision probability of two independent uniform words after mixing with the given coefficients. Then $`p^h C_\lambda\ge1`$ by Cauchy–Schwarz and

~~~math
        \mathbb E(p^h C_\lambda-1)
           \le p^h/M+(1-1/p)^{-h}-1
           \le p^{-1/(3K)}+O_T(1/p).
~~~

Except with probability at most this bound we have $`C_\lambda\lt 2p^{-h}`$. Thus the restricted output set has more than half the elements of $`\mathbb F_p^h`$. Adding it to itself covers the whole space, and the doubled alphabet fits in $0,\ldots,B-1$. This proves full coverage. A union bound over $`O_T(p^{\delta/2})`$ choices, including all initial lengths, yields the claimed probability. Counts are nondecreasing in length by zero padding. Using the initial lower bound at $`D_I`$ when $`D_I\le hK`$ together with (4), or full coverage otherwise, proves (1).

## Pressure on simultaneous dimensions

For the full interval $`I=[t_0,T]`$ there is an unconditional budget

~~~math
 \boxed{\displaystyle
       A_I+\frac34\sum_{t\in I}a_t^2
                 \le 6\ln T-6\ln\ln T+O(1).}                        \tag{5}
~~~

More generally the number of entries with $`a_t\ge\gamma`$ for $0\lt \gamma\lt 1$ is at most

~~~math
    \frac{3\ln T-3\ln\ln T+O(1)}
         {\ln((1-\gamma/2)/(1-\gamma))}.
~~~

Indeed the [dyadic trial comparison](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#comparing-neighboring-indices) gives

~~~math
   \sum_{t\in I}\ln\frac{1-a_t/2}{1-a_t}
      \le \ln\frac{W(2K)}{W(2^{t_0})}+O(2^{-6t_0})
      \le 3\ln T-3\ln\ln T+O(1)
~~~

by the [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The logarithm on the left has nonnegative Taylor coefficients beginning with $`a_t/2+3a_t^2/8`$. This proves (5) and the large-entry estimate.

In particular a dimension $h$ covered at the counting limit by the full list must satisfy $`h+\tfrac34\sum a_t^2\le 6\ln T-6\ln\ln T+O(1)`$. This upper bound applies even to arbitrary linear mixtures. A bound on such dimensions independent of $T$ would imply dyadic summability by the construction. The logarithmic budget does not give that bound.
