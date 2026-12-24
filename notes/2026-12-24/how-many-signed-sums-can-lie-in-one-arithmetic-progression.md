# How many signed sums can lie in one arithmetic progression?

## A uniform bound at every length

Let $p$ be an odd prime, $`n=\lceil\log_2p\rceil`$, and $x$ of order at least $n$ modulo $p$. Write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=A-A,\qquad S=\ln|A|,\qquad N=\ln p .
~~~

For $m$ a positive integer, $mD$ means a sum of $m$ copies of $D$. Suppose a monic irreducible integer polynomial with root $\alpha$ has degree $d\le n$, log Mahler measure $H$, and reduces to zero at $x$. Fix $C\ge 3$ and assume

~~~math
              T=nH+(C+10)d\ln n\lt N,\qquad n\ge 4.
~~~

For every arithmetic progression $I$ of length $U\ge1$ in the prime field, in any position and with any nonzero step, we have

~~~math
         \boxed{\displaystyle
          \ln |mD\cap I|\le T\left(\frac{\ln U}N+\frac1d\right)
                             \qquad (1\le m\le n^C).}               \tag{1}
~~~

Bounds on logarithmic cardinalities are understood to hold for the empty set as well.

For $a\ne0$ let $K(a,U)$ count the distinct bit lengths of $`|[az]_p|`$ with $z\in D$ and $`0<|[az]_p|\le U`$, using centered representatives modulo $p$. For every $1\le U\le p/2$,

~~~math
        K(a,U)\ln2
          \le T\left(\frac{\ln U+\ln(2n+1)}N+\frac1d\right)+\ln(2n).  \tag{2}
~~~

At [retained near-minimizers of vanishing rate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) take the lift there. We have $d\to\infty$, $d\ln n=o(S)$, $nH\sim S=o(N)$, so $T\sim S$. In particular for **all** nonzero $a$ and $0\le\theta\le1$, at least

~~~math
                        (1-\theta-o(1))\,S/\ln 2
~~~

different bit lengths occur above the cutoff $p^\theta$. This follows by subtracting (2) from the [total count](a-single-frequency-and-a-small-integer-minor.md#counting-occupied-scales-at-a-fixed-multiplier), with zero required when $p^\theta\ge p/2$. Below we give an additional loss for imposing short intervals simultaneously at several powers of $x$.

## Enlargement by repeated addition

Put

~~~math
            Q=\left\lfloor n^4\exp\big((N-T)/d\big)\right\rfloor .
~~~

Every set $B\subseteq mD$ has a well-defined lift in $\mathbb Z[\alpha]$ by reading the signed coefficients at $\alpha$. Indeed two lifts in the alphabet of $QmD$ with the same reduction have difference of absolute norm at most

~~~math
                 (2Q n^{C+1})^d e^{nH}\lt p .
~~~

The norm is divisible by $p$, since the difference reduces to zero. Hence the lifts agree. Conversely equal lifts have equal reductions. The sets $B$ and $QB$ can therefore be counted in the number field.

For $B$ nonempty let $k$ be the affine dimension of its lift over the rationals. We claim

~~~math
 \boxed{\begin{aligned}
    \ln |B|&\le kT/d,
    \\ \ln |QB|&\ge \ln |B|+k(N-T)/d\ \ge\ (N/T)\ln |B|.
 \end{aligned}}                                                       \tag{3}
~~~

Under all embeddings $\sigma$, rescale the readings by the respective denominators $`n^{C+1}\max(1,|\sigma\alpha|)^n`$. The points lie in the unit ball for the maximum of the complex moduli. Their real affine dimension is $k$ by the embedding isomorphism, or equivalently by invertibility of the Vandermonde matrix on the conjugates. Each pair is separated in this norm by at least

~~~math
                            \delta=n^{-C-1}e^{-nH/d}
~~~

since the nonzero integral difference has absolute norm at least one. In the affine span, the balls of radius $\delta/2$ centered at the points have disjoint interiors. They are contained in a ball of radius $2+\delta/2$ about one of the points. Thus $`|B|\le (1+4/\delta)^k\le e^{kT/d}`$.

If $k=0$ the rest is immediate. Otherwise take $`b_0,\ldots,b_k`$ in $B$ forming a simplex of maximal volume. In coordinates with origin $`b_0`$ and basis $`b_i-b_0`$, every point of $B$ has all coordinates in $[-1,1]$, by replacing the corresponding vertex. Inside $QB$ form translates of $B$ using $`3j_i`$ copies of $`b_i`$ for each $1\le i\le k$, filling the remaining places among $Q-1$ with $`b_0`$. Allow

~~~math
                0\le j_i\le \lfloor(Q-1)/(3k)\rfloor .
~~~

These translates are disjoint by their coordinate spacing. There are at least $(Q/(3k))^k\ge \exp(k(N-T)/d)$ of them. This proves (3).

Apply this to $B=mD\cap I$. Since $`|QI|\le QU`$ and $Q\le e^{N/d}$ we get (1). For (2) let $K=K(a,U)\ge1$. Take the [superincreasing multiples](a-single-frequency-and-a-small-integer-minor.md#counting-occupied-scales-at-a-fixed-multiplier) from just these $K$ bins. Their $2^K$ integer subset sums lie in $[0,2KU)$, and after reduction modulo $p$ they are in the dilation by $a$ of $\tfrac12 K(K+1)D$. At most $2n$ integers in that interval give any one residue. Since $K\le n$, (1) with length $\lceil 2KU\rceil\le(2n+1)U$ proves (2).

## Two sets and a short table of products

The next bound holds at **every prime**, without a lift. Let $`E,F\subseteq\mathbb F_p`$ each contain a nonzero element, let $a\ne0$, and suppose

~~~math
               M_{uv}=[a u v]_p,\qquad |M_{uv}|\le W
                                     \qquad(u\in E,\ v\in F).
~~~

Let $r$ be the rank of $M$ over $\mathbb Q$. For arbitrary positive integers $q,q'$,

~~~math
   \boxed{\displaystyle
       |qE|\,|q'F|\le
       \frac{\big((2q+1)(2q'+r+1)W\big)^r}{p^{r-1}} .}              \tag{4}
~~~

Also $p^{r-1}\le(\sqrt r W)^r$ by Hadamard on an invertible minor whose reduction has rank one. In particular $r\le n$ for $W\le p/n^2$, by applying the same argument to a minor of size $n+1$ if one exists, using $p\le2^n$.

Select an $r$ by $r$ minor with maximal absolute determinant. The selected rows form a basis, with the coefficient vector $`w_u`$ of each row in $[-1,1]^r$ by maximality. Write $`c_v\in\mathbb Z^r`$ for column $v$ restricted to the chosen rows. Thus

~~~math
                     w_u\cdot c_v=M_{uv}.
~~~

The $`c_v`$ generate a lattice $L\subseteq\mathbb Z^r$ of finite index $\Delta$. Each $`w_u`$ belongs to the dual lattice $`L^*`$. There is a nonzero linear functional $`\tau:L/pL\to\mathbb F_p`$ taking $`c_v`$ to $v$, given by any selected coordinate divided modulo $p$ by the corresponding $a u$. Each $`w_u`$, read as a functional on $L/pL$, is $`a u\,\tau`$. Reduction gives all functionals from $`L^*`$ by using a lattice basis. Thus the preimage in $`L^*`$ of the line spanned by $\tau$ has index $p^{r-1}$ in $`L^*`$. It contains $\mathbb Z^r$, since the selected rows have coefficient vectors the standard basis. It therefore contains exactly $\Delta/p^{r-1}$ cosets of $\mathbb Z^r$.

A sum of $q$ row coefficients determines the sum of the row labels modulo $p$, by pairing with one nonzero column. All such vectors lie in the above cosets in $[-q,q]^r$, giving

~~~math
                   |qE|\le (2q+1)^r\Delta/p^{r-1}.
~~~

A sum of $q'$ restricted columns determines the sum of their labels by $\tau$. These vectors lie in $L\cap[-q'W,q'W]^r$. Every coset of $\mathbb Z^r/L$ has a representative of maximum norm at most $rW/2$, by subtracting a nearest integer combination in the coordinates of the $r$ selected columns. Adding these representatives to that intersection gives disjoint sets of integer points in a cube of side $(2q'+r)W$. This gives

~~~math
                  |q'F|\le\big((2q'+r+1)W\big)^r/\Delta .
~~~

Multiplication proves (4).

Under the hypotheses of (1) suppose $r\le n$ and put $\theta=(\ln W)/N$. If $F\subseteq mD$ and $E$ is arbitrary, then

~~~math
             \frac{\ln |E|}N+\frac{\ln|F|}T
                        \le 1-r(1-\theta)+r/d.                        \tag{5}
~~~

If both $E,F\subseteq mD$, then

~~~math
       \boxed{\displaystyle
             \frac{\ln |E|+\ln |F|}T
                        \le 1-r(1-\theta)+2r/d .}                    \tag{6}
~~~

In fact $Q\le n^{-C-6}e^{N/d}$, so $3(2Q+r+1)\le e^{N/d}$. Apply (4) and (3) with $q'=Q$ and $q=1$ or $Q$ respectively.

## Short intervals at many shifts of a single multiplier

Let $`J\subseteq\{0,\ldots,n-1\}`$ be nonempty and let

~~~math
                 t=\dim_{\mathbb Q}\mathop{\mathrm{span}}
                              \{\alpha^j:j\in J\}.
~~~

In particular $t$ is at least the largest number of members of $J$ in an interval of $d$ consecutive integers. Suppose $B\subseteq A$ has at least two elements and, for every $j\in J$, the set $a x^j B$ is contained in some interval of diameter at most $W\le p/n^2$. The intervals may differ and may wrap around the cycle. Fix $`b_0\in B`$ and let $r$ be the rational rank of the centered matrix $`([a x^j (b-b_0)]_p)_{j\in J,b\in B}`$. With $\theta=(\ln W)/N$,

~~~math
      \boxed{\displaystyle
      \frac{\ln|B|}T\le 1-r(1-\theta)+\frac{2r}{d}
                               -\frac t d\left(1-\frac TN\right).}    \tag{7}
~~~

Indeed take $`E=\{0\}\cup\{x^j:j\in J\}`$ and $`F=B-b_0`$ in (4) with $q=q'=Q$. The extra zero row does not affect $r$. The affine rank in (3) is $t$ for $E$, so keep its lower bound $t(N-T)/d$ for $`\ln|QE|`$ in place of $`(N/T)\ln|E|`$.

For any fixed $`\theta<1`$ with $W=p^\theta$, $r$ is bounded solely in terms of $\theta$ by the minor bound. Consequently at retained near-minimizers of vanishing rate,

~~~math
                \frac{\ln|B|}{S}+\frac t d
                   \le \theta-(r-1)(1-\theta)+o(1).                 \tag{8}
~~~

This is simultaneous in the intervals, the multiplier and the shifts. For example, if $`|B|\ge\exp(\beta S)`$ with fixed $\beta>0$ then among any $d$ consecutive shifts at most $(\max(\theta-\beta,0)+o(1))d$ can meet the interval condition. Even two points force the upper bound $(\theta+o(1))d$. A rank of at least two costs a further $1-\theta$ in (8). The same proof permits $B$ in any translate of $mD$ with $2m\le n^C$.

## Visits with no prescribed mask

At the same retained inputs let $`B_0=mD`$ with $2m\le n^C$. Choose any $a\ne0$ and any centers $`b_i\in\mathbb F_p`$ for $`0\le i<n`$. For $`z\in B_0`$, record

~~~math
      u_i(z)=\frac{\ln\max(1,|[a x^i z-b_i]_p|)}N .
~~~

For fixed $`0<\delta\le1`$ and $`0\le\theta<1`$ we have

~~~math
 \boxed{\displaystyle
    \#\{z\in B_0:\#\{i:u_i(z)\le\theta\}\ge\delta n\}
                 \le \exp\big((\max(\theta-\delta,0)+o(1))S\big).}   \tag{9}
~~~

If all centers vanish and $\delta>\theta$, only zero qualifies.

Indeed divide the $n$ positions into full blocks of length $d$ and a final remainder. Since $d=o(n)$, some full block contains at least $(\delta-o(1))d$ visits. Take $J$ to be their positions. Then $`t=|J|`$ in (8) and the intervals have diameter at most $2p^\theta$. The factor of two costs $o(1)$ in the exponent in (8), by using (7). For each $J$ the set of all such $z$ has at most one member or obeys (8). When $\delta>\theta$ it can only have at most one, and this member is zero for the zero centers. Sum over at most $n2^d=\exp(o(S))$ masks. This proves (9), uniformly in the chosen centers and multiplier.

There is also one bound for all the ordered magnitudes together. Write $`u_{(1)}(z)\le\cdots\le u_{(n)}(z)`$ for the sorted list. For any fixed $0\le\beta\le1$, outside a single set of at most $\exp((\beta+o(1))S)$ values of $`z\in B_0`$,

~~~math
 \begin{aligned}
   u_{(j)}(z)&\ge\min(1,\beta+j/n)-o(1)\quad(1\le j\le n),
   \\ \frac1n\sum_{i=0}^{n-1}(1-u_i(z))
               &\le \tfrac12(1-\beta)^2+o(1).
 \end{aligned}                                                      \tag{10}
~~~

To see this, for fixed integer $L\ge2$ apply (9) for $\delta=h/L$, $1\le h\le L$, with $\theta=\min(1-1/L,\beta+\delta)$. Outside the union of the exceptional sets, use $h=\lfloor jL/n\rfloor$ for $j\ge n/L$. For the smaller indices, if $\beta>0$, also discard values with a single $`u_i(z)\le\min(1-1/L,\beta)`$. Their count is at most $\exp((\beta+o(1))S)$ by (1) and a union bound. This gives the first bound up to $O(1/L)$. Let $L$ grow sufficiently slowly, then sum over $j$ for the second bound. For zero centers and $\beta=0$, the only required exception is zero, by taking $\theta=\delta-1/L$ in the same argument.

These bounds limit how the occupied bit lengths can be distributed if uniform growth fails. They leave open the required lower bound proportional to $n$ independently of $S$.
