# Colouring returns of noncancelling pairs in windows

We delete all pairs with equal endpoints in the [one-window experiment](one-pair-per-window-and-the-distribution-of-covered-positions.md#a-test-using-one-interval). For the remaining pairs there is a second kind of cancellation, between two edges pointing in opposite directions. Forbidding these within each colour gives a test comparing two integer counts with no numerical margin required.

## A comparison of two counts

Take an $m$-bit prime $p$ and an element $x$ of order at least $m$ modulo $p$. Take an integer window length $4\le b\le m/6$ and put $j=6\lfloor m/(6b)\rfloor$. Use positions on the cycle of $m$ sites, represented in $[0,m)$ for evaluating powers.

* Choose $j$ ordered windows of $b$ consecutive sites, one for each slot. In each window choose two distinct positions $u,v$ in order, giving the directed edge $(u,v)$ of value $x^u-x^v$. The same choices may recur in different slots.
* Keep the tuples for which the sum of the edge values is zero modulo $p$. These are the **returns**.
* Colour each slot with one of $k$ labelled colours. A colouring is allowed if the sum in each colour is zero and no colour contains both $(u,v)$ and $(v,u)$ for any $u,v$. Empty colours are allowed. The prohibition is on the positions, regardless of the starts of the two windows.

Let $T_k$ count the allowed colourings of a uniform return and $U_k$ count the colourings imposing only the zero sum in each colour.

**Theorem.** Uniform exponential growth of the ordinary binary subset sums is equivalent to the following assertion.

> There is a fixed positive integer $k$ such that, for arbitrarily large $b$, for every sufficiently large $m$ depending on $b$ and every eligible input, the number of allowed coloured returns is at least the number of returns.

This just asks for $\mathbb E T_k\ge1$. In the growth case there is a fixed $k$ giving $\mathbb E T_k\ge e^{cj}$ with $c>0$. If growth fails, for each sufficiently large $b$ there are inputs of arbitrarily large bit length on which, for each fixed $k$ as $b\to\infty$,

~~~math
      \boxed{\begin{aligned}
           \ln\mathbb E T_k&=(-1/3+o(1))j/\sqrt b,
           \\ \ln\mathbb E U_k&=((k-1)/3+o(1))j/\sqrt b.
      \end{aligned}}                                                  \tag{1}
~~~

Thus the scale $j/\sqrt b$ in the unrestricted mean can be explained entirely by pairs of opposite edges. The case $k=1$ gives the log probability that a return has no such pair.

## Directed triangles under uniform growth

For the probability calculations choose each window start uniformly and choose two positions independently and uniformly within it. We impose distinctness in the event being counted. Write $`N_l`$ for the probability that $l$ such steps have distinct endpoints in each slot and their total value is zero. Write $`N'_l`$ for the same probability with no opposite pair of edges. Set $`N_0=N'_0=1`$.

For an edge $(u,v)$ with cyclic distance $h$ between its endpoints, $0<h<b$, the step probability and the sum of its squares are

~~~math
       w_{uv}=\frac{b-h}{m b^2},\qquad
       L=\sum_{u\ne v}w_{uv}^2
        =\frac{2}{m b^4}\sum_{h=1}^{b-1}(b-h)^2
        \sim\frac{2}{3mb}.                                          \tag{2}
~~~

Set $w_{uv}=0$ for $h\ge b$. Under uniform growth, meaning at least $e^{c_0m}$ distinct ordinary sums of subsets of the first $m$ powers starting at exponent zero at every sufficiently large eligible input, we have $N_j\le (C/b)^j$. Indeed, allowing equal endpoints gives the moment $D_j$ in the [Gaussian estimate used in (5)](one-pair-per-window-and-the-distribution-of-covered-positions.md#an-exact-sampling-law-and-two-lower-bounds). The factorial crossing there is bounded below by a positive constant times $m$ by dissociation. Thus $N_j\le D_j\le e^{m/b} j!/(c m)^j$ for some $c>0$, giving the claim for $m/b$ sufficiently large.

Partition the slots into $j/3$ triples in $j!/(6^{j/3}(j/3)!)$ ways. On each triple use a directed triangle with its three vertices in an interval of at most $1+\lfloor b/2\rfloor$ sites, disjoint from the vertices of the other triangles. There are at least $c_1 m b^2$ choices per triple for large $b$, since each earlier vertex excludes at most $C_1 b^2$ choices and $j\le m/b$. For example choose a starting vertex on the cycle and the next two vertices at distinct positive offsets at most $b/2$, and assign the edges going around this triangle to the slots of the triple in increasing order. The connected components recover the partition. Each edge has probability at least $1/(2mb)$. Each triangle sums to zero, so it can be assigned any single colour. Consequently

~~~math
      N_j\mathbb E T_k\ge
         \frac{j!}{6^{j/3}(j/3)!}
         \left(\frac{c_1 m b^2 k}{(2mb)^3}\right)^{j/3}
                      \ge (c_2 k^{1/3}/b)^j .
~~~

A sufficiently large fixed $k$ proves the growth direction. The probabilities give the desired count ratio because all ordered choices of starts and endpoints before any restrictions have the same probability.

## Two probabilities at a small unit

Replace the values by $\beta^u-\beta^v$ for a nontorsion algebraic unit $\beta$ of degree $d$ and log Mahler measure $H$. Require equality in $\mathbb Z[\beta]$. Assume

~~~math
         H\to0,\qquad bH^4\to1,\qquad d\ln(3m)=o(jH^6).
~~~

The last condition allows $m$ to be taken sufficiently large after fixing the unit and $b$. In particular $\ln m=o(jH^2)$ and $m/b=j+O(1)$. For a Haar character $\chi$ of $\mathbb Z[\beta]$ put $z_i=\chi(\beta^i)$ and

~~~math
      P(s)=\lim_{n\to\infty}\frac1n\ln\mathbb E
                \exp\left(s\sum_{i=0}^{n-1}\Re z_i\right),\qquad
       \frac1{4\tau}=\sup_{s>0}\frac{P(s)}{s^2}.
~~~

By the [pressure bounds (3)–(7)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure), $\tau\sim H$, with contact at $`s_*=2\tau\mu`$, $\mu\to1$, $`P(s_*)=\tau\mu^2`$. Keep $\tau$ exact in the normalization below. Put

~~~math
                 J=\frac{j\tau^2}{3},\qquad
                 B_l=\frac{l!}{(m\tau)^l}.
~~~

We will prove, uniformly over integers $0\le l\le j$,

~~~math
     \boxed{\displaystyle
             N_l\le B_l e^{J+o(J)},\qquad
             N'_l\le B_l e^{o(J)}.}                                   \tag{3}
~~~

Both estimates are equalities up to factors $e^{o(J)}$ whenever $l/j$ is bounded below by a positive constant. We first prove the unrestricted upper bound, with the precise coefficient in $J$ obtained from the overlaps of all windows.

### A Gaussian comparison

Here is the integral inequality used below. Let $S$ be a centered circular complex Gaussian vector with common coordinate variance $v>0$ and covariance matrix of operator norm at most $R$. For $q=R/v$ and nonnegative functions $f_i$,

~~~math
      \mathbb E\prod_i f_i(S_i)
                     \le\prod_i\big(\mathbb E f_i(S_i)^q\big)^{1/q}.   \tag{4}
~~~

To verify it in real coordinates, express $`S_i=\sqrt{v/2}\,B_i G`$ with $G$ a standard real Gaussian, $B_iB_i^{\mathsf T}=I_2$ and $\sum_i B_i^{\mathsf T}B_i\le q I$. The latter follows from the norm bound for the stacked matrix since the real covariance of $S$ has norm at most $R/2$. Absorb the scalar into the functions. Start with positive smooth functions bounded above and below with bounded derivatives. Let $P_t$ be the Ornstein–Uhlenbeck operator, averaging the function at $`e^{-t}y+\sqrt{1-e^{-2t}}\,G'`$ for a fresh standard Gaussian $G'$ of the appropriate dimension. Put $u_i=\ln P_t(f_i^q)$ and $U(y)=q^{-1}\sum_i u_i(B_i y)$. Differentiation of the Gaussian integral gives $\partial_t u_i=(\Delta-y\cdot\nabla)u_i+|\nabla u_i|^2$. Since $B_i$ has orthonormal rows, the linear operator commutes with composition by $B_i$. Gaussian integration by parts therefore gives

~~~math
     \frac{d}{dt}\mathbb E e^{U(G)}
      =\mathbb E e^{U(G)}
          \left(q^{-1}\sum_i|\nabla u_i(B_iG)|^2-|\nabla U(G)|^2\right)
      \ge0 ,
~~~

where the expectation acts on the whole product, and the inequality is the stacked matrix bound. Evaluate at zero and infinity for (4). Truncation and approximation in Gaussian $L^q$ followed by Fatou's lemma suffice for general nonnegative functions, using almost everywhere convergence along a subsequence for each marginal.

### The exponential integral for all windows

Let $A$ be the matrix averaging over the $b$ consecutive sites of each cyclic window and $`K=A^*A`$. The one-step transform omitting loops is

~~~math
               Y=m^{-1}\|Az\|_2^2-1/b .
~~~

Although $Y$ need not be positive, $\mathbb E Y^l=N_l$ by character orthogonality. Take $\delta=H^{5/2}$ and $\sigma=(1-\delta)\tau$. We claim

~~~math
                  \ln\mathbb E e^{\sigma mY}\le J+o(J).               \tag{5}
~~~

Let $G$ now have independent standard circular complex Gaussian coordinates of density $\pi^{-1}e^{-|w|^2}$. Linearize $`\exp(\sigma\|Az\|_2^2)`$ by averaging $`\exp(2\sqrt\sigma\,\Re\langle G,Az\rangle)`$ over $G$. With $`S=\sqrt b\,A^*G`$ and $`s_i=2\sqrt{\sigma/b}\,|S_i|`$, the [bound for arbitrary couplings (3)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure) gives

~~~math
             \mathbb E e^{\sigma mY}
                 \le e^{-\sigma m/b}\mathbb E_G \exp\sum_i P(s_i).
~~~

Write $u=H^{2+1/8}$. For a sufficiently small absolute $c>0$, the [small argument bounds (4)–(5)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-quadratic-bound-touching-the-pressure) and the defining bound for $\tau$ give

~~~math
  P(s_i)\le \frac{|S_i|^2}{b}
      \begin{cases}
          \gamma & (s_i\le u),
          \\ 1/2 & (u\lt s_i\le cH),
          \\ 1-\delta & (s_i>cH),
      \end{cases}
      \qquad \gamma=\sigma(1+C H^{9/8}) .
~~~

In the first range use $P(s)\le s^2/4+O(s^3/H)$. In the second use $H P(s)/s^2\ll H+(H/s)^2 e^{-c_0(H/s)^3}$.

Integrate $`\exp(\gamma\|S\|_2^2/b)`$ first. The multiplier is $\det(I-\gamma K)^{-1}$. Under this change of law $S$ is still circular Gaussian, with covariance $b K(I-\gamma K)^{-1}$. Indeed $`AA^*=A^*A`$ by cyclic translation. Since $0\le K\le I$ and $K_{ii}=1/b$, the common variance $v$ lies between $1$ and $(1-\gamma)^{-1}$ and the covariance norm is at most $R=b/(1-\gamma)$.

For the remaining exponential apply (4) with $q=R/v$. In each coordinate $D=|S_i|^2/v$ has exponential law of mean one. The residual raised to $q$ is bounded by one up to $D=b u^2/(4\sigma v)$, by $\exp((1/2-\gamma)D/(1-\gamma))$ up to $D=b c^2 H^2/(4\sigma v)$, and by $\exp((1-\delta-\gamma)D/(1-\gamma))$ above that point. Hence the marginal expectation is at most

~~~math
               1+O\left(e^{-c_3 b u^2/H}
                      +\delta^{-1}e^{-c_4\delta b H}\right)
                         =1+o(H^2).
~~~

Here $b u^2/H\asymp H^{-3/4}$ and $\delta bH\asymp H^{-1/2}$. Since $m/q=O(j)$, the log cost in (4) is $o(J)$.

Finally $`\mathrm{tr}\,K=m/b`$ and

~~~math
       \mathrm{tr}\,K^2
          =\frac{m}{b^4}\left(b^2+2\sum_{h=1}^{b-1}(b-h)^2\right)
          \sim\frac{2m}{3b}.
~~~

Expand the log determinant to obtain

~~~math
   -\sigma m/b-\ln\det(I-\gamma K)
      =(\gamma-\sigma)m/b+\frac{\gamma^2}2\mathrm{tr}\,K^2
                                 +O(\gamma^3m/b)
      =J+o(J).
~~~

This proves (5). All coefficients of the averaged exponential are nonnegative, so $(\sigma m)^l N_l/l!\le e^{J+o(J)}$ for every $l$. Since $j\delta=o(J)$ this gives the first half of (3).

## Inserting opposite pairs

For a list of edges write

~~~math
                R=\sum_{\{u,v\}}\min(n_{uv},n_{vu}),
~~~

where $`n_{uv}`$ counts directed occurrences and the sum is over unordered pairs of distinct positions. Thus $R$ is the maximum number of disjoint pairs of opposite slots, and $R=0$ is precisely the extra restriction defining $`N'_l`$. Write $`N_{l,h}`$ for the probability of a return without loops and with $R=h$, before conditioning.

Take any $l\le j$ and any integer $h=O(J)$. In a tuple counted by $`N'_l`$, insert $h$ pairs of opposite edges using distinct unordered pairs unused in the tuple. In each paired set of slots, summing the common edge and its orientation gives weight $L$ before exclusions. Each excluded unordered pair costs at most $2/(mb)^2$. The total excluded weight at each stage is at most $O(j/(mb)^2)=o(L)$, uniformly. The insertion is reversible by removing every opposite pair. The number of ways to choose and pair the new slots is $(l+2h)!/(l! 2^h h!)$. Conversely any tuple with $R=h$ admits a choice of $h$ pairs whose removal leaves no opposite pair. Dropping all exclusions therefore gives an upper bound. Altogether,

~~~math
       \frac{N_{l+2h,h}}{(l+2h)!}
           =\frac{N'_l}{l!}\frac{(L/2)^h}{h!} e^{o(J)}.              \tag{6}
~~~

Only the upper bound is needed for $h$ outside this range, where it holds without the error.

Take $h=\lfloor J\rfloor$ and keep this term of the averaged exponential in (5), even if $l+2h>j$. Since $(\sigma m)^2 L/2\sim J$, Stirling's formula gives

~~~math
       e^{J+o(J)}
            \ge \frac{(\sigma m)^l N'_l}{l!}
                    \frac{((\sigma m)^2 L/2)^h}{h!} e^{o(J)}
            = \frac{(\sigma m)^l N'_l}{l!}e^{J+o(J)} .
~~~

This proves the second bound in (3).

## A matching lower bound without opposite pairs

Suppose $l\le j$ and $l/j$ is bounded below by a positive constant. Take

~~~math
            n=\left\lfloor\frac{l}{\tau\mu^2}\right\rfloor,\qquad
            a=\frac nm\asymp H^3,\qquad
            X=\frac1n\sum_{i=0}^{n-1}\Re z_i .
~~~

Thus $b/n=o(H^2)$. Restrict all starts to the windows contained in $[0,n)$ and let $`w'_{uv}`$ be the corresponding weights, without normalizing their total. The one-step transform omitting loops on these windows is

~~~math
       D=\sum_{u\lt v} w'_{uv}(z_u\bar z_v+\bar z_u z_v)
        =\frac1m\sum_{y=0}^{n-b}
               \left(\left|\frac1b\sum_{i=0}^{b-1}z_{y+i}\right|^2-\frac1b\right).
~~~

We have $-a/b\le D\le a$. The generating function imposing the extra restriction is

~~~math
       F(t)=\prod_{u\lt v}
         \left(e^{t w'_{uv} z_u\bar z_v}
               +e^{t w'_{uv}\bar z_u z_v}-1\right).
~~~

At each unordered pair we use just one orientation with any positive multiplicity, or none. Integrating the coefficient enforces the return, so $`N'_l\ge l!\,\mathbb E[t^l]F(t)`$.

### A coefficient bound uniform in the character

Fix a sufficiently small absolute constant $\eta>0$. We claim

~~~math
       \begin{aligned}
        l![t^l]F(t)&\ge D^l e^{-o(J)}
                                          &&(D\ge\eta a),
        \\ l!|[t^l]F(t)|&\le (\eta a)^l e^{o(J)}
                                          &&(D<\eta a).
       \end{aligned}                                                    \tag{7}
~~~

As in the [coefficient recursion for disjoint lists](how-rare-are-disjoint-lists-in-an-equal-sum.md#coefficients-away-from-a-small-mean), write $`\ln F(t)=Dt+\sum_{s\ge2}c_s t^s`$. Each factor with argument $`w'_{uv} t`$ is uniformly close to one on a fixed small disk in that argument. The coefficient estimate on the disk, $`\sum_{u<v} w'_{uv}\le a`$ and $`\max w'_{uv}\le1/(mb)`$ give

~~~math
                    |c_s|\le C^s a (mb)^{1-s}.
~~~

When $D\ge\eta a$, let $f_i=[t^i]F(t)$ and $R_i=i f_i/(D f_{i-1})$, starting at $R_1=1$. Logarithmic differentiation yields

~~~math
       R_i=1+\sum_{s=2}^i
               \frac{s c_s}{D^s}\prod_{q=1}^{s-1}\frac{i-q}{R_{i-q}} .
~~~

As long as the preceding ratios exceed $1/2$, the right side differs from one by $O_\eta(l/(amb))$ by a geometric series. Since $l/(amb)=O(H/b)=o(H^2)$, induction and multiplication prove the first line of (7). When $D<\eta a$ we have $|D|\le\eta a$ for large $b$. Use the circle of radius $l/(\eta a)$, on which the higher terms in the log have sum of absolute values $O_\eta(l^2/(amb))=o(J)$. The coefficient bound on this circle and Stirling prove the other line of (7).

### A tilt on the prefix

Under the tilt by $`e^{n s_* X}`$ we have $|X-\mu|\le H^2$ with probability at least $1/2$ eventually. In fact the [finite prefix estimate (8)](the-sharp-covering-threshold-for-one-pair-per-window.md#a-lower-bound-on-the-return-probability) bounds the log normalizer below by $`nP(s_*)-O(d\ln(3m))`$. The pressure upper bound at $`s_*+t`$ gives log moment generating function for $nt(X-\mu)$ at most $nt^2/(4\tau)+O(d\ln(3m))$ under this tilt for $`|t|\le s_*/2`$. Take $t=\pm2\tau H^2$ and use $d\ln(3m)=o(lH^4)$.

On this event Jensen on the windows gives $D\ge a(X^2-O(b/n+1/b))$, because the average real part of the window means differs from $X$ by $O(b/n)$. In particular $D\ge\eta a$. As $`P(s_*)=\tau\mu^2`$, we have

~~~math
       \begin{aligned}
       l\ln D-ns_* X+nP(s_*)
           &\ge l\left(\ln\frac{l}{m\tau}
                    +2\ln(X/\mu)-2X/\mu+1\right)-o(J)
           \\ &\ge\ln B_l-o(J).
       \end{aligned}
~~~

The linear error vanishes at $X=\mu$ and the quadratic error is $O(lH^4)=o(J)$. Changing measure back and applying (7) gives a contribution at least $B_l e^{-o(J)}$ to the integrated coefficient multiplied by $l!$. On the rest with $D\ge\eta a$ the coefficient is nonnegative. The other range costs at most $(\eta a)^l e^{o(J)}$, exponentially smaller in $l$ since $B_l^{1/l}/a\to1/e$ and $\eta$ is small. Thus

~~~math
                           N'_l=B_l e^{o(J)}.                         \tag{8}
~~~

Now keep the term with $h=\lfloor J\rfloor$ pairs in (6), starting from length $l-2h$ in place of $l$. By (8) the resulting lower bound matches (3), proving $N_l=B_l\exp(J+o(J))$ whenever $l/j$ is bounded below.

## The colouring counts and the distribution of opposite pairs

Choosing the slots of the colours before filling them gives

~~~math
     N_j\,\mathbb E T_k
       =\sum_{l_1+\cdots+l_k=j}
          \frac{j!}{l_1!\cdots l_k!}\prod_{i=1}^k N'_{l_i} .
~~~

For $`U_k`$ use $`N_{l_i}`$ in place of $`N'_{l_i}`$. In each summand the factorials cancel those of the $`B_{l_i}`$, giving $`B_j`$ before exponential factors. Apply (3) for the upper bounds since $(j+1)^k=e^{o(J)}$. For matching lower bounds take a single term with all sizes differing by at most one and use (8) and its unrestricted counterpart. Dividing by $`N_j`$ gives

~~~math
           \ln\mathbb E T_k=-J+o(J),\qquad
           \ln\mathbb E U_k=(k-1)J+o(J).                              \tag{9}
~~~

Moreover, for any fixed $C>0$ and all integers $0\le h\le C J$, (6) with $l=j-2h$ gives the local Poisson rates on the return law,

~~~math
           \boxed{\displaystyle
               \Pr(R=h)=e^{-J+o(J)}\frac{J^h}{h!}.}                  \tag{10}
~~~

In particular $R/J\to1$ in probability. For the tails outside a fixed multiple of $J$ use the upper bound in (6) together with (3) to majorize the probabilities by $e^{-J+o(J)}((m\tau)^2L/2)^h/h!$ for all $h$. The mean parameter in this bound is asymptotic to $J$. Stirling on bounded multiples and the geometric decay of the majorant above $2J$ give the asserted concentration.

### Transfer to a prime cycle

If uniform growth fails, use the [tuning and prime selection argument](the-sharp-covering-threshold-for-one-pair-per-window.md#tuning-the-measure-and-passing-to-primes) at each sufficiently large $b$ with target $b^{-1/4}$. This gives $H=b^{-1/4}+O(b^{-1/2})$ at a nontorsion unit and arbitrarily large primes with an eligible multiplier $x$. We can arrange $d\ln(3m)\le jH^7$ and $d\ln(3m)+mH<\ln p$. Every sum of edge values in any colour uses at most $2j$ terms. If nonzero at the unit, its absolute norm is at most $\exp(d\ln(3m)+mH)$, too small to vanish at the reducing root modulo $p$. Thus all the returns and all their colourings agree exactly. Now $J\sim j/(3\sqrt b)$ and $J\to\infty$. By (9) this proves (1) and rules out the stated comparison for each fixed $k$ under failure.

The argument leaves open whether some fixed number of colours suffices to make the allowed coloured count at least the uncoloured count for the specified primes and multipliers.

## A prescribed growing number of colours

There is also a test using a specified function of $b$, with no choice of a fixed $k$. For example take $k=\lfloor b^{1/6}\rfloor$. The comparison $\mathbb E T_k\ge1$ with the same quantifiers on $b,m,p,x$ is again equivalent to uniform growth.

More generally, under failure there is an absolute $c>0$ and there are inputs at each sufficiently large $b$ with arbitrarily large bit length on which

~~~math
     \boxed{\displaystyle
           \ln\mathbb E T_k\le -c j b^{-2/5}
                         \qquad(1\le k\le c b^{1/5}).}                 \tag{11}
~~~

For $k=o(b^{1/5})$ the log equals $(-1/3+o(1))j b^{-2/5}$. Thus even allowing a growing palette cannot guarantee as many allowed coloured returns as uncoloured ones under failure. Under growth the triangle construction already gives the comparison for every $k$ above a fixed constant.

For (11) choose the units with target $b^{-1/5}$, so $bH^5\to1$, and take $d\ln(3m)\le jH^8$. Retain $J=j\tau^2/3$, $B_l=l!/(m\tau)^l$ and use $\delta=H^3$, $\sigma=(1-\delta)\tau$. We need an absolute constant in

~~~math
                \ln\mathbb E e^{\sigma mY}\le J+O(jH^3).             \tag{12}
~~~

Repeat the [Gaussian integral](#the-exponential-integral-for-all-windows), this time integrating with $\gamma=\sigma$. The trace expansion costs $J+O(jH^3)$ since $`\mathrm{tr}\,K^2=2m/(3b)+O(m/b^3)`$, $m/b=j+O(1)$ and $\sigma/\tau=1-H^3$. The first range now uses $s_i\le H^2$ and retains the cubic error in the integrand. With $D=|S_i|^2/v$, $q=b/(v(1-\sigma))$, the remaining exponent after taking the $q$-th power satisfies

~~~math
       q(P(s_i)-s_i^2/4)
          \le C q s_i^3/H\ll\sqrt{H/b}\,D^{3/2}.
~~~

This upper bound is at most $D/2$ in this range for small $H$, since $D\ll bH^3$. Using $e^y-1\le y e^y$ for $y\ge0$, the excess over one contributed by this part of the marginal integral is at most

~~~math
              C\sqrt{H/b}\int_0^\infty D^{3/2}e^{-D/2}\,dD=O(H^3).
~~~

The two larger ranges contribute at most $O(e^{-c_5 bH^3}+\delta^{-1}e^{-c_6\delta bH})=o(H^3)$ as before. Inequality (4) proves (12).

For $h=\lfloor J\rfloor$ in (6) we can replace the log error by $O(J/b^2)$, since each insertion loses only a relative $O(j/(mb))$ of $L$. Also $(\sigma m)^2 L/2=J(1+O(H^3+1/b+1/j))$ by (2). Stirling and $\ln m=o(jH^3)$ show that the extra factor from inserting opposite pairs into the series contributes $J+O(jH^3)$ to its log. As $j\delta=jH^3$, we get from (12)

~~~math
               N'_l\le B_l e^{C_7 jH^3}\qquad(0\le l\le j)
~~~

with an absolute constant. The matching lower bounds (8) and $N_j\ge B_j\exp(J-o(J))$ still hold. Indeed the prefix proof uses $b/n=o(H^2)$, $1/b=o(H^2)$, $H/b=o(H^2)$ and $d\ln(3m)=o(jH^4)$, all valid here. The upper bound for $N_j$ follows from (12).

Summing the coloured terms and using a single colour for the reverse inequality now gives

~~~math
       -J-o(J)\le\ln\mathbb E T_k
          \le -J+O(kjH^3)+k\ln(j+1)+o(J).
~~~

Since $J\sim jH^2/3$, this proves both claims, first for $k=o(H^{-1})$ and then for $k\le c b^{1/5}$ by taking $c$ sufficiently small. The [transfer to a prime cycle](#transfer-to-a-prime-cycle) works simultaneously for all these counts.
