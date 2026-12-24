# How many multipliers put many signed sums in a short interval?

## Counting exceptional multipliers

Take $n=2^j$, an $n$-bit prime $p$ and $x$ of order at least $n$ modulo $p$. Put

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=A-A,\qquad S=\ln|A|,\qquad s=S/n .
~~~

Let $`s_j`$ minimize $s$ at length $n$. Use the [retained indices](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image) with $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, $`s\le(1+O(1/j))s_j`$ and $s\to0$. Use $kD$ for a sum of $k$ copies of $D$. Fix $C\ge0$, let $1\le k\le n^C$, and for $a\ne0$ put

~~~math
 N_a(T)=\max_{\substack{I\text{ interval in }\mathbb F_p\\ |I|\le T}}
               \#\{z\in kD:az\in I\}.
~~~

Fix $`0<\eta\le1`$. For any positive integer $T$ with $\ln(p/T)/S\to\infty$,

~~~math
 \boxed{\displaystyle
       \#\{a\in\mathbb F_p^\times:N_a(T)\ge e^{\eta S}\}
                       \ \le\ T p^{-\eta+o(1)}.}                     \tag{1}
~~~

For instance at $T=\lfloor p^\theta\rfloor$ with fixed $`0<\theta<1`$, the exponent of $p$ is at most $\theta-\eta+o(1)$. This counts the multipliers even if each uses its own interval and its own set of witnesses. Just counting one pair of witnesses gives $T p^{o(1)}$.

The same conclusion holds when the event in (1) is replaced by

~~~math
 \#\left\{\left\lfloor\log_2 |[az]_p|\right\rfloor:
          z\in D,\quad 0<|[az]_p|\le T\right\}
                          \ge\eta S/\ln2,                            \tag{2}
~~~

using centered representatives modulo $p$. Indeed with $K$ bins the [integer construction in (8)](a-single-frequency-and-a-small-integer-minor.md#counting-occupied-scales-at-a-fixed-multiplier) gives $2^K$ distinct integer subset sums in $[0,2KT)$ using at most $K(K+1)/2$ copies of $D$, after multiplication by $a$. Apply (1) with $2nT+1$ and $k=n^2$.

There is also a bound nearer the typical interval size. Fix $c>0$ and an integer $t\ge2$. Write $\rho=1-\eta$ and $`u_+=\max(u,0)`$. Then

~~~math
 \boxed{\begin{aligned}
     T\le p\, e^{-c S}
     &\quad\Longrightarrow\quad
       \#\{a\ne0:N_a(T)\ge e^{\eta S}\}
                 \le T p^{-\Delta+o(1)},
     \\ \Delta&=\left(\eta-\frac{\rho}{t-1}\right)_+
                   \left(1-\frac{2t\rho}{c}\right)_+ .
 \end{aligned}}                                                       \tag{3}
~~~

For example at $T=\lfloor p e^{-c S}\rfloor$, at most $p^{o(1)}$ multipliers can have $`N_a(T)\ge e^{S-o(S)}`$, by taking $\eta$ arbitrarily close to one. For $\eta>1/2$ the choice $t=2$ already saves a fixed power of $p$ whenever $c>4(1-\eta)$. The same bounds hold for (2), applying (3) with $2nT+1$ and any slightly smaller positive $c$. Taking $c$ and then $t$ arbitrarily large gives (1). These restrictions on hypothetical small rates leave the required absolute lower bound for $s$ open.

## Growth under repeated addition

Write $Z=2kD$. We use

~~~math
 \ln|tZ|\le (1+o(1))S,\qquad
 \ln |qU|\ge (\ln|U|/S-o(1))\ln p
 \quad\text{for every nonempty } U\subseteq Z,                       \tag{4}
~~~

with a single integer $q$ satisfying $\ln q=o(S)$. The first bound follows by [alphabet growth (2)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber) and complementation.

For the second, take the [lifted unit and degree bounds](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). Write $d$ for the degree of the unit $\alpha$, $H$ for its log Mahler measure. We use

~~~math
   nH\sim S,\qquad d\ln n=o(S),\qquad
   S\gg n(\ln\ln n/\ln n)^3,\qquad \ln p/d=o(S).
~~~

The last estimate follows from $\ln d\gg s^{-1/3}\ln(1/s)$ and $H\sim s$. Choose one lift of each element of $U$ by an integer polynomial in $\alpha$ of degree less than $n$ with coefficients bounded by $2k$. For each embedding $\sigma$ its absolute value is bounded by $`R_\sigma=2kn\max(1,|\sigma\alpha|)^n`$. Thus

~~~math
             P=\sum_\sigma\ln R_\sigma=nH+O_C(d\ln n)\sim S .
~~~

Normalize the embedding coordinates by these radii. Two different lifts are separated in the maximum norm by at least $e^{-P/d}$ by the integral norm of their difference. In the real affine span of dimension $h$ this gives $`|U|\le(1+2e^{P/d})^h`$ by disjoint balls. Here $h$ is also the rational affine dimension, by the invertible real embedding map on the power basis, identifying conjugate coordinates.

Take $q=\lfloor\exp((\ln p-P)/d)/4\rfloor$. The difference of two sums of $q$ lifts has absolute norm at most $`(2q)^d e^P<p`$ and so equality after reduction implies equality upstairs. Using any $h+1$ affinely independent lifts yields at least $(q/(d+1))^h$ distinct sums by arbitrary coefficients up to $\lfloor q/(d+1)\rfloor$ on the last $h$ and padding with the first. Since $`h/d\ge\ln|U|/S-o(1)`$ and $d\ln(q/(d+1))\sim\ln p$, this proves (4).

## Selecting a short list of constraints

If $\Delta=0$, counting just one pair proves (3). Otherwise fix

~~~math
          \rho<\beta\lt c/(2t),\qquad
          \mu=\eta-\rho/(t-1)>0 .
~~~

For each $a$ counted in (3), subtract one fixed witness from the others. We obtain a set $`U\subseteq Z\setminus\{0\}`$ of size at least $e^{\eta S}-1$ with $`|[az]_p|\le T`$ for every $z\in U$. This set may depend on $a$.

For a nonempty list $`y=(y_1,\ldots,y_\ell)`$ from $U$ define

~~~math
 \begin{aligned}
 F(y)&=\{v\in\mathbb F_p: |[v y_i]_p|\le T\text{ for every }i\},
 \\ \Lambda(y)&=\{m\in\mathbb Z^\ell:m\bmod p\in\mathbb F_p y\},
 \\ V(y)&=\mathop{\mathrm{span}}_{\mathbb R}
                 \big(\Lambda(y)\cap[-T,T]^\ell\big),\qquad
 r(y)=\dim V(y).
 \end{aligned}
~~~

The lattice points in the box correspond bijectively to $F(y)$ since $`2T<p`$. Start with any one element of $U$. Call $z\in U$ admissible to append when

~~~math
 |F(y,z)|\le e^{-\beta S}|F(y)|\qquad\text{or}\qquad r(y,z)\lt r(y).     \tag{5}
~~~

Stop when fewer than half of $U$ are admissible. Otherwise append any admissible element and repeat. The rank stays positive since $a$ remains in $F(y)$. Projection shows that each increase is by at most one and requires the first inequality in (5). Thus at most $\ln p/(\beta S)$ steps can increase the rank or keep it unchanged, and there can be no more decreasing steps than increasing steps. In particular $\ell\le1+2\ln p/(\beta S)=O((\ln n)^3)$.

We will prove two bounds for a terminal list. First, $`|F(y)|\le(2T+1)e^{-(\ell-1)\beta S}`$. Second, regardless of length, $`|F(y)|\le T p^{-\mu+o(1)}`$. Write $F=F(y)$, $V=V(y)$ and $\Gamma=\Lambda(y)\cap V$. For the second bound, write $W$ for the inadmissible elements of $U$. We claim that for every $z\in W$ there is a rational linear form $`f_z`$ on $V$ with least positive denominator $`b_z`$ on $\Gamma$, satisfying

~~~math
 \begin{aligned}
  b_z(1+\|f_z\|)&\le \exp(\beta S+o(S)),
  \\ b_z f_z(m)&\equiv b_z v z\pmod p
       \quad (m\in\Gamma,\ m\bmod p=v y).
 \end{aligned}                                                       \tag{6}
~~~

The norm here is Euclidean operator norm. The forms are determined by $y,z$.

## The lattice for an appended constraint

We detail the count behind (6). For a rational subspace $`V_0`$ spanned by box points of $\Lambda(y)$, write $`\Gamma_0=\Lambda(y)\cap V_0`$, $`r_0=\dim V_0`$. Its number of points in $[-T,T]^\ell$ is

~~~math
                      e^{o(S)} T^{r_0}/\det\Gamma_0,                 \tag{7}
~~~

with Euclidean covolume in its span and a two-sided error. Indeed a fundamental region given by nearest lattice points has radius at most $`r_0\sqrt\ell T`$ by rounding in a basis of independent box points. This gives the upper bound by comparing volumes. For the lower bound some translate of the Euclidean ball of radius $T/2$ in $`V_0`$ contains at least its volume divided by the covolume, by averaging over a fundamental region. Subtract one of these points. The volume factors cost $O((\ell+1)\ln(2+\ell))=o(S)$ in logarithms. The same bounds work after appending a coordinate.

At any stage, if projection of $V(y,z)$ onto the old coordinates has a nonzero kernel, the enlarged space is $`V_0\times\mathbb R`$ for such a $`V_0\subseteq V(y)`$. Its lattice has index $p$ in $`\Gamma_0\times\mathbb Z`$ since each old point prescribes exactly one last residue. By (7) the new count is at most $`e^{o(S)}(T/p)|F(y)|`$.

In particular every rank increase costs at least $c S-o(S)>2\beta S$ in log size. Because decreases are no more frequent than increases and adding a constraint never enlarges the count, these two kinds of step together cost at least $\beta S$ per step on average. Steps of unchanged rank cost at least $\beta S$ by (5). Starting with $2T+1$ choices gives the first bound for a terminal list.

Now fix a terminal list and $z\in W$. Projection must have zero kernel by the same estimate and (5). Consequently $V(y,z)$ is a graph over $V$, since its rank cannot have decreased. The graph is rational by its integer spanning set. Denote its linear form by $`f_z`$. The projection of its lattice has some finite index $`i_z`$ in $\Gamma$. The covolume of the graph lattice is

~~~math
                   i_z\det\Gamma\sqrt{1+\|f_z\|^2}.
~~~

Now (7) and the stopping rule give $`i_z\sqrt{1+\|f_z\|^2}\le e^{\beta S+o(S)}`$. For every $m\in\Gamma$ the graph point above $`i_z m`$ lies in the enlarged lattice. Thus $`b_z`$ divides $`i_z`$, and the last coordinate satisfies $`i_z f_z(m)\equiv i_z v z\pmod p`$. Since $`i_z<p`$, cancellation gives (6).

## How many denominators can occur?

Group $z\in W$ by $`b_z`$, then group these classes by their dyadic sizes. There are $O(S)$ size ranges. Since $`|W|\ge |U|/2`$, some range contains $M$ classes of sizes between $L$ and $2L$ with $ML\ge e^{\eta S-o(S)}$. On their union we claim

~~~math
                      M^t L\le e^{S+o(S)}.                           \tag{8}
~~~

Consequently $M^{t-1}\le e^{\rho S+o(S)}$ and $L\ge e^{\mu S-o(S)}$.

Every relation $`z_1+\cdots+z_t=z_{t+1}+\cdots+z_{2t}`$ among the chosen residues gives the same relation among their forms. Indeed evaluate on a box point $m\in\Gamma$ and multiply by the product of the $2t$ denominators. By (6) the result is divisible by $p$ and has absolute value at most

~~~math
                2t\sqrt{\ell}\, T \exp(2t\beta S+o(S))\lt p.
~~~

It must vanish. Such points span $V$, proving the assertion.

For any prime power dividing one denominator in a relation, it must divide at least one other denominator. Otherwise that form, being a signed sum of the others, would have denominator dividing their least common multiple. For each subset $`J\subseteq\{1,\ldots,2t\}`$ of size at least two, form an integer $`d_J`$ by multiplying one copy of a prime $l$ for each level $h\ge1$ at which the indices with $`l^h\mid b_{z_i}`$ are exactly $J$. Include the empty product one. Then

~~~math
                         b_{z_i}=\prod_{J\ni i}d_J .
~~~

At each index $i$ the list $`(d_J:J\ni i)`$ has at most $M e^{o(S)}$ possibilities. Indeed each possible product is at most $\exp(\beta S+o(S))$ and has only $\exp(o(S))$ ordered decompositions into a fixed number of factors. For the latter estimate, primes up to $\sqrt S$ cost $`O_{t,\beta}(\sqrt S\ln S)`$ in logarithms, and larger primes occur with total multiplicity $`O_{t,\beta}(S/\ln S)`$.

The number of denominator tuples of relations is at most $(M e^{o(S)})^t$. To see this, take a uniform such tuple, determined by its list of all $`d_J`$. By the entropy chain rule in a fixed ordering of $J$, the sum of the entropies of the $2t$ index lists is at least twice the entropy of the full list. Each variable is present at least twice, and conditioning on just the preceding variables of a sublist can only increase its conditional entropy. This gives the claimed count.

For each denominator tuple the first $2t-1$ residues determine the last, so at most $(2L)^{2t-1}$ relations use this tuple. Conversely Cauchy–Schwarz gives at least $`(ML)^{2t}/|tZ|`$ relations in total. Use (4) to get (8).

## One small product table

Select one of these denominators $b$ and let $`U_b`$ be its class. For every $v\in F$ and $`z\in U_b`$, take the box point representing $v$ in (6). It gives

~~~math
                         |[v b z]_p|\le T\exp(\beta S+o(S)).
~~~

Let $E$ be the dilation of $`qU_b`$ by $b$. By (4),

~~~math
             |E|\ge p^{\mu-o(1)},\qquad
             |[v e]_p|\le R=T\exp(\beta S+o(S))
                      \quad(v\in F,\ e\in E),
~~~

where the error absorbs $\ln q=o(S)$.

Put $l=\lfloor p/(10R)\rfloor$. At every frequency in the $l$-fold sumset $lE$, the real part of the exponential sum of $F$ is at least $`|F|/2`$ by the triangle inequality on centered distances. Parseval gives $`|lE|\le 4p/|F|`$. For $`|F|>4`$, Cauchy–Davenport therefore gives $`l(|E|-1)\le4p/|F|`$. In particular

~~~math
                          |F|\le T p^{-\mu+o(1)}.               \tag{9}
~~~

For $`|F|\le4`$ the same inequality follows from $`|E|\le 2R+1`$ by using the nonzero element $a$ of $F$.

## Counting by a random list

Choose independent uniform samples from $Z$. For each exceptional $a$ test these samples in order. The first sample must belong to its $U$. At each later step before stopping, the sample must be admissible. Stop at the first failure or at a terminal list. Conditional on any nonterminal successful prefix (including the empty one), the probability of a successful next choice is at least

~~~math
               \gamma=(e^{\eta S}-1)/(2|Z|)\ge e^{-\rho S-o(S)} .
~~~

Thus for each $a$ the expected weight $\gamma^{-\ell}$ on terminal success, with weight zero on failure, is at least one. Indeed at every step the conditional expected weight of a successful prefix does not decrease, and the number of steps is bounded.

For any fixed sample sequence and length $\ell$, all $a$ reaching terminal success at that length belong to the same $F(y)$. Bound (9) needs just one such $a$ to provide the sets $U,W$. With $\lambda=(\ell-1)S/\ln p$, the two estimates for $`|F(y)|`$ therefore bound the total weight at this length by

~~~math
       T p^{\rho\lambda-\max(\beta\lambda,\mu)+o(1)}
                         \le T p^{-\mu(1-\rho/\beta)+o(1)}.
~~~

The maximum occurs at $\lambda=\mu/\beta$. Sum over the $O((\ln n)^3)$ possible lengths, take expectations and let $\beta$ tend up to $c/(2t)$. This proves (3).
