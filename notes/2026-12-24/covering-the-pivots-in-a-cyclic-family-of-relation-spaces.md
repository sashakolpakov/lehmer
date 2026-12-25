# Covering the pivots in a cyclic family of relation spaces

## A logarithmic improvement for all periods

Let $\alpha$ be a nontorsion unit with small $H=\ln M(\alpha)$. Assume exponent gcd one and that no nontorsion unit of at most its degree has log measure at most $H/2$. Take $q\ge2$ and put $B=qH$. For a finite set $A$ of integer positions use the lattice cost

~~~math
        C(A)=\min_M \{\ln\det M+u(|A|-\mathop{\rm rank} M)\},
                                      \qquad u=\ln\sqrt 2,
~~~

minimizing over sublattices of the integer relations on the powers of $\alpha$ indexed by $A$, with covolume in the span. Let $`z_q(A)`$ be total variation distance to uniform modulo $q$ of a uniform position in a nonempty $A$.

**Theorem.** With positive absolute constants, uniformly through $q\le\exp(cH^{-1/3}\ln(1/H))$,

~~~math
   \boxed{\displaystyle
      C(A)-H|A|\gg H|A|z_q(A)\sqrt{\frac{\ln(2+B)}{1+B}} .}          \tag{1}
~~~

The same theorem holds for the [stripped unit on an odd stride](independent-tests-on-the-rows-of-an-odd-stride.md#independent-tests-on-the-rows), $\gamma=\alpha^{ma}$ with $a$ the exponent gcd at $\alpha^m$, using its own log measure $(m/e)H$ in place of $H$ and the period range there. The same applies on even strides for the admissible moduli there. We give the [consequence for ordinary sums](a-residue-bound-without-the-logarithmic-loss-at-every-period.md) separately.

The [earlier covering bound](covering-periodic-masks-by-translates-of-their-relations.md#a-bound-beyond-the-inverse-of-the-log-measure) has $\ln(2+B)$ in the denominator inside the square root. Here a first union leaves a small space of unresolved linear constraints. For the last translate we prescribe the inclusion of just its pivot positions in this union. Doing so can be a rare event. The proof compares its probability with the much smaller probability of a rank obstruction on the overlap.

## The spaces on one period

Write $G=\mathbb Z/q$, using representatives in $[0,q)$. For $I\subseteq G$ define

~~~math
  E(I)=\lim_{N\to\infty} C(I+q[0,N))/N-H|I|,
      \qquad \widehat I(v)=q^{-1}\sum_{j\in I}\exp(2\pi\mathrm i vj/q).
~~~

Over $\mathbb Q(T)$ let $`V_I`$ be the stable span of the rows of the greatest-rank optimizers on these lists, writing the coordinate at $i+qj$ as $T^j$ in column $i$. Put $`W_I=V_I^\perp`$ for the bilinear pairing **inside the labels in $I$**, and $`k(I)=\dim W_I`$. We use the following properties of these spaces.

The [periodic cost and formal rank estimates (3)–(4)](covering-periodic-masks-by-translates-of-their-relations.md#the-formal-rank-of-an-optimizing-lattice) give
$E(I)\ge0$ and $k(I)\ll E(I)$. The spans increase by nesting and stabilize in the finite set of columns. The function $E$ is submodular, translation invariant and zero on the empty set.

The [Fourier bound (8)](covering-periodic-masks-by-translates-of-their-relations.md#progressions-and-fourier-coefficients) gives $`\max_{v\ne0}|\widehat I(v)|\ll E(I)/B`$. Both this and the rank bound below apply also on the odd stride by the [proof with the adjusted constants](independent-tests-on-the-rows-of-an-odd-stride.md#applying-the-periodic-lattice-estimate).

If $`V_I`$ contains the coordinate vectors at all labels in $R\subseteq I$, then

~~~math
                E(I)/B\ge\frac{|R|}{6q}(1-|R|/q)-|I\setminus R|/q . \tag{2}
~~~

Indeed these vectors survive in the specialization at $\alpha^q$ by using a polynomial basis of the saturated module. The rank of their image over $\mathbb Q(\alpha^q)$ is at least $`e(|R|/q)(1+(1-|R|/q)/6)`$ by the [label rank estimate](independent-tests-on-the-rows-of-an-odd-stride.md#a-rank-gain-for-every-power-of-the-new-unit), with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Each dimension costs at least $B/e$ by the formal rank estimate. Subtract $`H|I|`$.

On $I=U\cup(J+t)$ any vector of $`W_I`$ restricts to $`W_U`$ on $U$ and to the translated $`W_J`$ on $J+t$. A shift of the primal space multiplies a coordinate by $T$ at a wrap, so the dual shift multiplies it by $T^{-1}$. This follows by nesting, allowing an extra period. For uniform $t$ we use the [dimension inequality (12)](covering-periodic-masks-by-translates-of-their-relations.md#random-translates-of-the-mask-and-the-relations) in the form

~~~math
  \mathbb E_t k(U\cup(J+t))
    \le (1-|J|/q)k(U)+(1-|U|/q)k(J)+k(U)k(J)/q .                    \tag{3}
~~~

In fact the expected ambient codimension of the sum of the translated primal spaces is at most $`(q-|U|+k(U))(q-|J|+k(J))/q`$. Subtract the expected number of absent labels.

## A rank test for the last translate

Let $`\rho=|J|/q\in[1/8,7/8]`$ and suppose $E(J)/B=\delta>0$ is small and

~~~math
                        k(J)\ll\delta^{-1}\ln(1/\delta).
~~~

There is a fixed set $P\subseteq J$ of size $k(J)$ with the following property. For every $U$ with $k(U)\le\delta^{-1/10}$, except on a fraction $O(\delta^{1/4})$ of the shifts $t\in G$,

~~~math
 \boxed{\displaystyle
 P+t\subseteq U\ \Longrightarrow
 \ V_{U\cup(J+t)}\text{ contains all but at most }q\delta^{7/5}
                   \text{ of its coordinate vectors}.}             \tag{4}
~~~

In particular the exceptional shift estimate is unconditional. We do not condition on the event in the left side of (4).

**The pivots.** Evaluate the dual spaces at real $T\downarrow0$ away from the finitely many poles and rank drops for these finitely many matrices. Multiply coordinate $i$ by $T^{-i/q}$. A dual shift by $t$ is now a permutation and a common scalar $T^{-t/q}$. Choose a set $P$ of independent rows of a column basis matrix of the rescaled $`W_J`$ minimizing the order at zero of its maximal minor. The basis normalized to the identity on $P$ tends to zero off $P$. Indeed any nonzero entry there is a ratio of minors exchanging one label, and its order is nonnegative and nonintegral since the two labels differ modulo $q$. Thus $P$ is fixed before $U$ is chosen.

**Removing a few coordinates and rescaling the rest.** Write $K=k(U)$ and $\lambda=\delta^{-3/2}/q$. We may erase a fixed set $`R_0\subseteq U`$ of at most $K/\lambda$ labels. For each sufficiently small $T$ we can then multiply the remaining coordinates by positive factors at most one, with at most $K/\lambda$ factors below one, so that an orthonormal column basis $A$ of the resulting projected space has row vectors $`a_i`$ with

~~~math
        \|a_i\|^2\le\lambda,\qquad
               \sum_i a_i^{\mathsf T}a_i=\mathrm{Id}.                \tag{5}
~~~

Use zero rows on erased and absent positions. To see this, whenever deleting a set of coordinates drops the current rank by at least $\lambda$ times its nonzero size, delete it. The total number erased is at most $K/\lambda$ and the decisions can be fixed over the rational function field since row ranks are unchanged for all sufficiently small $T$. If the remaining rank is zero there is nothing to balance.

Otherwise for a full column basis matrix $D$ on the remaining rows minimize over $`x_i\ge0`$

~~~math
         \ln\det(D^{\mathsf T}\mathop{\rm diag}(e^{-x_i})D)
                                   +\lambda\sum_i x_i .
~~~

This function is coercive. By Cauchy–Binet the first term is bounded below by a constant depending on $D$ minus the minimum weight of a row basis with weights $`x_i`$. By greedily taking cheapest independent rows this weight is the integral over $v\ge0$ of the rank lost on deleting $`\{i:x_i>v\}`$. The loss on every nonempty set is strictly less than $\lambda$ times its size, with a common strict margin in the ratio by finiteness. This proves coercivity. At the minimum the derivative in $`x_i`$ is $`\lambda-\|a_i\|^2`$ for the orthonormalized space with row factors $`e^{-x_i/2}`$. It is nonnegative, with equality for every positive $`x_i`$. Taking traces proves (5) and the bound on the number of changed coordinates.

**Testing the overlap.** Put $`M_i=a_i^{\mathsf T}a_i`$. Uniformly for each small $T$,

~~~math
 \mathbb E_t\left\|\sum_{i\in J+t} M_i-\rho\,\mathrm{Id}\right\|_{\rm F}^2
     \ll \delta^2 q\sum_i\|M_i\|_{\rm F}^2
     \le \delta^2 q\lambda K\le\delta^{2/5},                         \tag{6}
~~~

where the implied constant in the first bound can be carried through. This is Parseval on each entry using the Fourier bound for $J$, followed by (5). Except on $O(\delta^{2/5})$ of the shifts, restriction to $J+t$ retains at least $\rho/2$ of the squared norm of every vector in this balanced space.

The probability that $P+t$ meets an erased or changed coordinate is at most $`2|P|K/(q\lambda)\ll\delta^{2/5}\ln(1/\delta)`$. Also

~~~math
            \mathbb E_t\sum_{i\in P+t}\|a_i\|^2
                        \le |P|K/q\ll\delta^{9/10}
~~~

by $k(J)\ll B\delta$ and $H\le1$. Thus outside $O(\delta^{1/4})$ of the shifts the squared norm on $P+t$ is at most $\rho/8$ of the total.

Suppose $P+t\subseteq U$ and all three tests succeed. A dual vector on the union restricts on $J+t$ to a vector with norm off $P+t$ at most $o(1)$ times its norm on $P+t$, by the normalized basis above. Erasing or shrinking coordinates of $U$ preserves this inequality on the overlap since no pivot is changed. But the restriction on $U$ after these changes has at least $\rho/2$ of its squared norm in the overlap and at most $\rho/8$ on the pivots. Hence it vanishes. The vector on $J+t$ then vanishes as well, leaving only the erased coordinates. This conclusion includes either space being zero.

All tests are simultaneous for each sufficiently small $T$. Along a subsequence the erased set and the list of successful shifts are fixed, by finiteness. The vanishing off the erased coordinates therefore holds identically for the rational dual space. Since $K/\lambda\le q\delta^{7/5}$, this proves (4).

## A union with a prescribed set of pivots

We claim that for $\rho\in[1/8,7/8]$,

~~~math
              \delta=E(J)/B\gg\sqrt{\ln(2+B)/(1+B)}.                 \tag{7}
~~~

Suppose otherwise along a sequence. We have $B\to\infty$ by (2) and $k(J)\ll E(J)$, which also give $\delta>0$. Set $L=\ln(1/\delta)$. Then $\delta\to0$, $\ln B\ll L$, and

~~~math
                 B\delta^2=o(L),\qquad k(J)\ll B\delta .
~~~

In particular we can use (4). All constants below are absolute unless indexed by a fixed large constant $`A_0`$.

**The first union.** Write $a=1-\rho$. Choose an integer $m$ with $`A_0\delta\le a^m<A_0\delta/a`$. There exists a union $`U_0`$ of $m$ translates of $J$ with

~~~math
  Y=1-|U_0|/q\in[a^m/2,2a^m],\qquad
        E(U_0)\le C B\delta,\qquad k(U_0)\ll_{A_0} L^2,              \tag{8}
~~~

where $C$ is independent of $`A_0`$. Use independent uniform translates. The [mean cost estimate (11)](covering-periodic-masks-by-translates-of-their-relations.md#random-translates-of-the-mask-and-the-relations) gives mean at most $E(J)/\rho$. By (3), the mean of $`k(U_0)`$ is at most

~~~math
     q\left((a+k(J)/q)^m-a^m\right)
              \ll m a^{m-1} k(J)\ll_{A_0} L^2
~~~

since $mk(J)/q\ll LH\delta=o(1)$. The missing fraction has mean $a^m$ and variance $O(m^2 a^{m-1}\delta^2)=o(a^{2m})$. Indeed the missing set of one copy has normalized intersection with its uniform translate of mean $a^2$ and variance $\ll a\delta^2$ by Parseval. The second moment after $m$ copies is the mean of the $m$-th power of that intersection fraction. Taylor expansion on $[0,a]$ gives the bound. Markov's inequality and concentration give (8).

Let $`D=G\setminus U_0`$. For at least half of all shifts $t$,

~~~math
       |D\setminus(J+t)|/q\ge Y/16,\qquad
                    |D\cap(P+t)|\le4Y|P| .                          \tag{9}
~~~

Indeed the first fraction has mean $aY$ and variance $\ll Y\delta^2$ by the Fourier bound on $J$. For the second use its mean, including the case $P=\varnothing$.

**Small sets with controlled marginal cost.** Put $\tau=\delta^{1/40}$. We construct $F\subset G$ with density $\theta$ satisfying $`\tau<\theta\le C_0\tau`$, where $`C_0`$ is an absolute constant, such that

~~~math
  E(F)\ll L B\delta,\qquad
   E(U\cup(F+z))-E(U)\ll (LB\delta/\tau)\, |(F+z)\setminus U|/q        \tag{10}
~~~

for every $U,z$. First intersect $l=O(L)$ independent translates of $J$, choosing $l$ with $`4\tau\le\rho^l<4\tau/\rho`$. The density has variance $O(l^2\rho^{l-1}\delta^2)=o(\tau^2)$ by the same calculation as in (8). Some intersection thus has density between $2\tau$ and $64\tau$, and its cost is at most $l E(J)$ by nonnegativity and submodularity. Take $`C_0=64`$ and minimize $E(F)/(\theta-\tau)$ over the stated range. Its minimum $M$ is at most $O(LB\delta/\tau)$. For every subset $F'$ of a translate of $F$, we have $`E(F')\ge M(|F'|/q-\tau)`$, using nonnegativity below the threshold. Apply this to $U\cap(F+z)$ and use submodularity to prove (10).

**Covering the marked labels.** Choose independently a uniform shift $t$ and a Poisson number of independent uniform translates of $F$, with mean $`c_1/\tau`$ for a small fixed $`c_1>0`$. Write $U$ for their union with $`U_0`$. For each fixed $t$ satisfying (9),

~~~math
  \Pr(P+t\subseteq U\mid t)
       \ge (1-\exp(-c_1\theta/\tau))^{|D\cap(P+t)|}
       \ge \exp(-O_{A_0,c_1}(B\delta^2))=\exp(-o(L)).               \tag{11}
~~~

Indeed the counts for the individual shifts are independent Poisson variables, by expanding the Poisson probability and the multinomial probabilities. Each specified label is hit with probability $`1-\exp(-c_1\theta/\tau)`$. These increasing events are positively correlated. For completeness two increasing functions of one variable have nonnegative covariance by taking the product of their differences on independent copies. Conditioning and induction give the same for increasing functions of independent variables, and iteration gives the product bound.

We check that, except with probability $`O_{A_0}(\delta^{1/20})`$, the following all hold,

~~~math
      |U\setminus U_0|/q\le Y/32,\quad
            E(U)\le(C+1)B\delta,\quad k(U)\le\delta^{-1/10}.         \tag{12}
~~~

The number of translates is at most $`2c_1/\tau`$ except with probability $\exp(-\Omega(1/\tau))$ by the Poisson exponential moment. For a uniform translate the fraction $`|D\cap(F+z)|/q`$ has mean $Y\theta$ and variance $\ll Y L^2\delta^2$ by (10) and the Fourier estimate on $F$. By Chebyshev and a union bound the probability that any of the first $`\lfloor 2c_1/\tau\rfloor`$ fractions exceeds $2Y\theta$ is $`O_{A_0}(L^2\delta/\tau^3)`$. Choose $`4c_1 C_0\le1/32`$. This proves the first estimate, and summing (10) now costs at most $O(LB\delta Y/\tau)=o(B\delta)$.

For the dimension, condition only on the number $`l'\le2c_1/\tau`$ of translates. The expected $k(U)$ is at most

~~~math
    \left(k(U_0)+ l'Y k(F)\right)\exp(l' k(F)/q)
                  \ll_{A_0} L^2/\tau .
~~~

This follows by (3) since the missing fraction never exceeds $Y$, $k(F)\ll LB\delta$ and $l' k(F)/q=o(1)$. Markov's inequality gives the required error since $L^2\delta^{1/10}/\tau=O(\delta^{1/20})$.

**The contradiction.** The probability of (9) and the pivot inclusion together is at least $\tfrac12\exp(-o(L))$. This exceeds the combined exceptional probabilities in (12) and (4), because $U$ is independent of $t$ before imposing the inclusion. On some common outcome set $I=U\cup(J+t)$. Its missing fraction is at least $Y/32$ by (9) and (12). Its cost is at most $(C+2)B\delta$ by submodularity. But (4) and (2) give

~~~math
    E(I)/B\ge \frac{1-Y-\delta^{7/5}}6\,\frac{Y}{32}
                       -\delta^{7/5}.
~~~

This contradicts $`Y\ge A_0\delta/2`$ upon choosing $`A_0`$ sufficiently large before passing to the limit. This proves (7).

## From one period to the original positions

For $`0<\rho<1/8`$ take $\lceil1/(4\rho)\rceil$ independent translates of $J$. Their union has density at most $3/8$ and some such union has density at least $1-\exp(-1/4)$. Its cost is at most the sum of the costs by nonnegativity and submodularity. For $`7/8<\rho<1`$ do this on the missing positions and take the intersection of the corresponding translates of $J$. We obtain in all cases

~~~math
       E(J)\gg B\rho(1-\rho)\sqrt{\ln(2+B)/(1+B)} .
~~~

The [multiplicity level inequality (14)](covering-periodic-masks-by-translates-of-their-relations.md#arbitrary-sets-of-positions) sums this over the sets $`J_i`$ of labels occurring at least $i$ times in $A$. Their uniform distributions with weights $`|J_i|/|A|`$ mix to the residue law of $A$, so $`\sum_i |J_i|(1-|J_i|/q)\ge |A|z_q(A)`$. This proves (1).

## A growing price for a missing dimension

Write $`C_v`$ for the cost at price $v$ instead of $u$. For every $v\ge u$ the proof gives, with the same period range and absolute implied constant,

~~~math
      \boxed{\displaystyle C_v(A)-H|A|
           \gg H|A|z_q(A)\sqrt{\frac{\ln(2+B/v)}{1+B/v}}.}           \tag{13}
~~~

To check this use the optimizing spaces at price $v$ throughout. Rescale the periodic excess by $1/v$ and $B$ by $1/v$ in the proof from (2) onward. The ratio of the two is unchanged by rescaling. The Fourier bound on this ratio follows by $`C_v\ge C_u`$. The full rank charge (2) follows from the same formal rank argument at price $v$. In that argument adjoining a projected quotient of an optimizer costs at most $v$ per new dimension, by comparison with its kernel. The bound on $k$ now follows since each dimension missing from an optimizer costs at least $v-H\ge v/2$ above baseline. Nesting and the shift inequality hold at every price. The only other use of $H$ after (2) is the bound $B/q\le1$, which holds for $(B/v)/q$ as well. This verifies (13).
