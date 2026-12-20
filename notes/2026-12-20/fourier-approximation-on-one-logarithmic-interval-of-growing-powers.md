# Fourier approximation on one logarithmic interval of growing powers

There is a degree-independent version of the [obstruction to Fourier approximation modulo one](approximating-growing-powers-modulo-one-by-bounded-fourier-sums.md). It applies on a much shorter interval and allows the total variation of the proposed correction to grow. In particular, the approximation problem on this interval already has an obstruction for **every real base tending to one from above**. A construction specific to algebraic units would have to use their arithmetic to overcome it.

## Statement

Let $h=\ln|z|>0$ tend to zero, with arbitrary complex $z$, and take $\theta\in\mathbb C$ with $|\Re\theta|\ge\epsilon$ and $|\theta|\le C$ for fixed $\epsilon,C>0$. Write $L=\ln(1/h)$. Fix $0<A<B$ and put

~~~math
 J=\{j\in\mathbb Z:A L\le hj\le B L\},\qquad
 E_j=\Re(\theta z^j)-\Re\int_{\mathbb R/\mathbb Z}e^{2\pi i jt}\,d\nu(t).
~~~

Here $\nu$ is any finite complex measure, varying with the input, with $`\|\nu\|_{\rm TV}=o(L)`$. We use $`\|u\|_{\mathbb R/\mathbb Z}`$ for distance to an integer.

**Theorem.** There is a subset $G\subseteq J$ depending on $z,\theta,A,B$ alone, with $|G|\ge (|J|-1)/2$, such that the $E_j$ with $j\in G$ are asymptotically equidistributed modulo one. The assertions hold along every sequence with the stated hypotheses. For real bases one can use all of $J$. In particular,

~~~math
 \begin{aligned}
  \frac1{|J|}\sum_{j\in J}\|E_j\|_{\mathbb R/\mathbb Z}^2
     &\ge \frac1{24}-o(1) &&\text{for complex bases},
  \\ \frac1{|J|}\sum_{j\in J}\|E_j\|_{\mathbb R/\mathbb Z}^2
     &= \frac1{12}+o(1) &&\text{for real bases}.
 \end{aligned} \tag{1}
~~~

The first constant is sharp. For $z=i e^h$, real $\theta$ and $\nu=0$, all odd indices give zero. The even indices give a real base $-e^{2h}$, or one can use the explicit set $G$ below, which consists of the even indices in this case.

For $0<\rho<1/2$, at most $(2\rho+o(1))|J|$ of the real-base indices have $`\|E_j\|_{\mathbb R/\mathbb Z}\le\rho`$. Thus the lower bound on the total squared error is still a positive constant times $|J|$ on **any** subset of fixed positive relative size. Take $\rho$ smaller than one quarter of that size. The same argument works for complex bases on any subset of relative size at least $1/2+\delta$ for fixed $\delta>0$.

In the real case, the squared sum in (1) times $h$ is asymptotic to $(B-A)L/12$. Here $B-A$ can be any fixed positive constant. These intervals alone imply divergence faster than $L$ on wider intervals $[1,n)$ with $nh/L\to\infty$. If $z$ is a conjugate with $h$ at least a fixed positive fraction of the log Mahler measure $H\to0$, this width condition holds whenever $d\ln(6n)=o(nH)$ for degree $d$. Indeed $nh\to\infty$, hence $L\le\ln n$ eventually.

## A derivative estimate at a variable scale

Write $e(u)=e^{2\pi i u}$. We give the elementary differencing argument for the exponential sum estimate used here. Fix an integer $d\ge2$ and $0<\eta\le1/8$. Put $\sigma_d(\eta)=\eta/(10\cdot4^d)$. On a real interval of length at most $N$, where $N\ge h^{-1/3}$, suppose that $f$ is real and $d$ times continuously differentiable with

~~~math
  0\lt l\le |f^{(d)}|\le u,\qquad
  u\le h^\eta,\qquad N^d l\ge h^{-\eta},\qquad
  u/l\le h^{-\sigma_d(\eta)}.
~~~

Then for some $c=c(d,\eta)>0$ uniformly as $h\to0$,

~~~math
                        \left|\sum_n e(f(n))\right|\ll N h^c,         \tag{2}
~~~

where $n$ ranges over the integers of the interval.

For $d=2$ replace $f$ by $-f$ if necessary. The consecutive differences $D_n=f(n+1)-f(n)$ are increasing with increments between $l$ and $u$. Put $v=\sqrt l$, eventually smaller than $1/4$. There are $O(1+Nu)$ integer bands in their range. In each band the count of indices whose difference is within $v$ of an integer is $O(1+v/l)$. On the intervening runs use

~~~math
           e(f(n))=\frac{e(f(n+1))-e(f(n))}{e(D_n)-1}.
~~~

The reciprocal on the right has supremum and total variation $O(1/v)$ as $D_n$ increases from $m+v$ to $m+1-v$ for an integer $m$. This follows from the cotangent formula or integration of the absolute derivative. Summation by parts and the possible last term give a bound $O((1+Nu)/\sqrt l)$. Dividing by $N$ gives (2).

For $d\ge3$ use

~~~math
                   X=\left\lfloor\min(N/2,h^{\eta/2}/(2u))\right\rfloor
                                \gg h^{-\eta/2}.
~~~

Writing $S$ for the sum, one has

~~~math
  \frac{|S|^2}{N^2}\ll \frac1X+
         \frac1X\sum_{r=1}^{X-1}\frac1N
         \left|\sum_n e(f(n+r)-f(n))\right|.
~~~

The inner sum uses the overlap of the two intervals. To see the inequality extend the summands by zero, average their $X$ consecutive translates, apply Cauchy–Schwarz on at most $2N+2$ indices and expand. Shifts $r<h^{\eta/8}X$ cost $O(h^{\eta/8})$. For the others the derivative of order $d-1$ lies in absolute value between $rl$ and $ru$, since $f^{(d)}$ has constant sign. We have $ru\le h^{\eta/4}$ and $N^{d-1}rl\ge h^{-\eta/4}$ eventually. Indeed if the first term gives the minimum defining $X$, the latter product is at least a constant times $h^{\eta/8}N^d l$. Otherwise it is at least a constant times $N^{d-1} h^{5\eta/8+\sigma_d(\eta)}$. The required ratio bound is unchanged since $\sigma_{d-1}(\eta/4)=\sigma_d(\eta)$. Induction proves (2).

## Treating an arbitrary angle

Fix $d>2(B+2)$ integral, put $\eta=\min(1/8,A/3)$ and choose $0<\tau<\sigma_{d+1}(\eta)/3$. Write $z=e^{h+i\phi}$ and $u_j=\arg\theta+j\phi$. Use

~~~math
                    G=\{j\in J:|\cos u_j|\ge h^\tau\}.
~~~

For real bases every index qualifies. More generally if no two omitted indices are adjacent, we already have $|G|\ge(|J|-1)/2$. Otherwise write $\phi$ modulo $\pi$ as a step of absolute value $s\ll h^\tau$ since two successive phases are within $O(h^\tau)$ of $\pi/2$ modulo $\pi$. At index zero the distance from $\pi/2$ modulo $\pi$ is bounded below in terms of $\epsilon/C$. Hence any omission implies $s\max J\gg1$, and thus $s|J|\gg_{A,B,\epsilon,C}1$. Counting visits of the progression to these intervals gives at most

~~~math
              O\big((1+s|J|)(1+h^\tau/s)\big)=O(h^\tau|J|)
~~~

omissions. This proves the lower bound in all cases.

For any fixed integer $m\ne0$ we claim that for some $c>0$,

~~~math
   \sup_{v\in\mathbb R}
    \left|\sum_{j\in G}e(m\Re(\theta z^j)+vj)\right|
                              \ll |J| h^c .                         \tag{3}
~~~

By partitioning the circle into $\lfloor h^{-1/2}\rfloor$ equal intervals and comparing two of the first $\lfloor h^{-1/2}\rfloor+1$ multiples, find $1\le q\le h^{-1/2}$ with $q\phi$ at distance $O(\sqrt h)$ from $2\pi\mathbb Z$. Let $\lambda=qh+i\psi$ where $\psi$ is the corresponding principal argument of $z^q$. Put $N=1/|\lambda|$ and $\chi=\arg\lambda$. Then $N\gg h^{-1/2}$ and $qN\le 1/h$.

Split $J$ into residue classes modulo $q$, each into consecutive blocks of at most $\lfloor N\rfloor$ terms. There are $O(|J|/N+q)=O(|J|/N)$ blocks. In a block starting at $j_0$ write $j=j_0+qt$ and extend $t$ to the real interval between the first and last block indices. The derivative of order $r=d,d+1$ of the phase in (3) is

~~~math
       m|\theta|e^{h(j_0+qt)}N^{-r}
                     \cos(u_{j_0}+\psi t+r\chi).
~~~

For every $u$,

~~~math
   |\cos u|\le(2d+1)\max\big(|\cos(u+d\chi)|,|\cos(u+(d+1)\chi)|\big).
~~~

Indeed $|\sin\chi|$ is at most twice that maximum by the subtraction identity, and $|\sin(d\chi)|\le d|\sin\chi|$. The test for inclusion in $G$ and the two tests for derivative cosine of absolute value at least $h^\tau/(2d+1)$ each change truth value only boundedly many times per block since $|\psi|N\le1$. For integer $t$, $\cos u_j=\cos(u_{j_0}+\psi t)$. Partition the real block at the test boundaries, handling isolated points individually, and keep only the intervals belonging to $G$ under this extension. On each one, some fixed order $r=d$ or $d+1$ meets its derivative test throughout.

There the derivative bounds have ratio $O(h^{-\tau})$, since $qhN\le1$. Their upper bound is $O(h^{-B}N^{-r})=O(h^{r/2-B})$ and their lower bound times $N^r$ is at least a constant times $h^{-A+\tau}$. These satisfy (2) for all sufficiently small $h$. The uniformity in the linear twist comes from $r\ge2$. Summing over the blocks proves (3), decreasing $c$ if needed for isolated points.

## Allowing the Fourier correction

Replacing $\nu$ by half the sum of itself and its conjugate reflection makes its indicated Fourier coefficients real and equal to their previous real parts, without increasing the total variation. For each $m\ne0$ the phase multiplier from subtracting this correction is the Fourier transform of

~~~math
                    \sum_{r\ge0}\frac{(-2\pi i m)^r}{r!}\nu^{*r},
~~~

with zeroth term the unit mass at zero. Its variation is at most $`\exp(2\pi |m|\|\nu\|_{\rm TV})=h^{-o(1)}`$. Integrating (3) against this measure gives $|G|^{-1}\sum_{j\in G}e(m E_j)\to0$. Trigonometric polynomial approximation gives the asserted equidistribution, and integrating squared distance on the circle proves (1).

In particular the same argument with $m=1$ alone gives a positive lower bound for the mean squared distance on $G$ even for $`\|\nu\|_{\rm TV}\le c_1 L`$ with sufficiently small fixed $c_1>0$. Use $`1-\cos(2\pi t)\le2\pi^2\|t\|_{\mathbb R/\mathbb Z}^2`$. To turn this into a Salem gap one would need an arithmetic construction that forces a smaller error at such a cost. The estimate itself is independent of integrality.
