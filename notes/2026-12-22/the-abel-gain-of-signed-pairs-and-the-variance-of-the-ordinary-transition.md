# The Abel gain of signed pairs and the variance of the ordinary transition

We give a two-sided estimate. The generating function of **ordinary** entropy increments, evaluated at two positive arguments, controls the average gain from replacing every weight by a signed pair. In the reverse direction the average gain bounds the variance of the transition, up to an explicit error. Both estimates apply to any finite abelian group.

## Two probability laws

Use a nonempty finite list of nonzero elements in a finite abelian group. Let $`H_k`$ be the mean entropy in bits of the sum of $k$ independent fair bits on independent uniform positions, given all positions. Write $`P_k`$ for the corresponding mean entropy on $k$ independently drawn signed pairs. Each pair uses two independent uniform positions, one fair sign and one fair bit. Reveal the positions and the signs in this experiment. Both experiments allow repetitions.

The sequence $`J_k=H_{k+1}-H_k`$ starts at one and decreases weakly to zero by data processing and boundedness of $`H_k`$. Define an integer random variable $X$ by

~~~math
       \Pr(X>k)=J_k\quad(k\ge0),\qquad
       H_k=\mathbb E\min(k,X),\quad \Delta_k=k-H_k=\mathbb E(k-X)_+ .
~~~

Its probability generating function is

~~~math
       A(q)=\mathbb E q^X
          =1-(1-q)\sum_{k\ge0}J_k q^k
          =(1-q)\sum_{k\ge0}\Pr(X\le k) q^k .
~~~

Choose the unique $q\in(0,1)$ with $A(q)=1/2$ and put $r=q^2$, $h=1/\ln(1/q)$. Use the quantities

~~~math
       V=A(q^2)-\tfrac14=\mathop{\mathrm{Var}}(q^X),\qquad
       D=(1-r)^2\sum_{k\ge1} r^k(P_k-H_k).
~~~

Thus $D/r$ is the expectation of $`(P_k-H_k)/k`$ at a random count of probabilities $(1-r)^2 k r^{k-1}$. The two probability laws have different roles. One records where the marginal entropy changes. The other averages the gain at the scale specified by that change.

## The two-sided estimate

With absolute constants we have

~~~math
      \boxed{\displaystyle
             \frac r3 V-C(1-r)^{1/4}\le D\le C' V .}                 \tag{1}
~~~

There is no assumption on the shape of the transition. The lower estimate also holds for arbitrary $`0<q<1`$ if $V$ is replaced by $A(q^2)-A(q)^2$. The centering $A(q)=1/2$ is used for the upper estimate.

### From changes of ordinary entropy to a gain

The [comparison using the whole entropy deficit](recovering-a-fixed-fraction-of-the-entropy-deficit-with-signed-pairs.md#the-comparison) gives

~~~math
               P_k\ge H_{k+\lfloor\Delta_k/3\rfloor}-C k^{3/4}.
~~~

Indeed at the larger count $`l=k+\lfloor\Delta_k/3\rfloor`$ at most $k$ pairs are needed since $`\Delta_l\ge\Delta_k`$. Let $X'$ be an independent copy of $X$. Then

~~~math
 \begin{aligned}
     P_k-H_k
       &\ge \mathbb E\min(\Delta_k/3,(X-k)_+)-O(k^{3/4})
       \\ &\ge \tfrac13\mathbb E\min((k-X')_+,(X-k)_+)-O(k^{3/4}).
 \end{aligned}
~~~

For the second line use concavity in the first argument and $`\Delta_k=\mathbb E(k-X')_+`$.

For integers $`0\le a<b`$ with $L=b-a$, summing the triangular weights gives

~~~math
 (1-r)^2\sum_{k=a}^b r^k\min(k-a,b-k)
          =r^{a+1}(1-r^{\lfloor L/2\rfloor})(1-r^{\lceil L/2\rceil}).
~~~

To see this, count the levels $j\ge1$ with $a+j\le k\le b-j$ and sum the two geometric series. For even $L$ the result is $r(q^a-q^b)^2$. For odd $L$ subtract $r^{a+1}q^{L-1}(1-q)^2$ from this expression. Finally

~~~math
     \mathbb E\big[1_{\{X'\lt X\}}(q^{X'}-q^X)^2\big]
                         =\mathop{\mathrm{Var}}(q^X).
~~~

Summing the lower estimate gives the left side of (1), since $`(1-r)^2\sum_{k\ge1} k^{3/4}r^k\ll(1-r)^{1/4}`$ by concavity under a geometric law.

### From a gain back to changes of ordinary entropy

The upper bound of (1) holds with $C'=1+1/(2-\ln4)$ and an additional factor $r$ on the right. At integer counts,

~~~math
      P_k-H_k\le \mathbb E(k-X)_+,\qquad
      P_k-H_k\le \mathbb E\min(k,(X-k)_+).
~~~

The first follows from $`P_k\le k`$. For the second, take $2k$ ordinary bits and disclose the parity within each of $k$ disjoint pairs. This leaves the signed-pair experiment up to known translations. Conditioning cannot increase mean entropy, so $`P_k\le H_{2k}`$.

Write $d(t)$ for linear interpolation of $`P_k-H_k`$ between successive nonnegative integers. Both upper bounds remain true at real $t\ge0$. For fixed integer $X$ the first expression inside the expectation is linear on each unit cell and the second is concave on each such cell. With $\lambda=-\ln r$ we have exactly

~~~math
             D=r\int_0^\infty \lambda^2 e^{-\lambda t} d(t)\,dt .
~~~

Indeed $d(0)=0$, and the integral with the factor $r$ on a single tent $`(1-|t-k|)_+`$ for $k\ge1$ is $(1-r)^2 r^k$ by integrating on the two sides.

Use the first upper bound up to $m=(\ln4)/\lambda$ and the second above $m$. For fixed $X=x$ put $z=2q^x$. Integrating the two bounds against $\lambda^2 e^{-\lambda t}$ gives $B(z)/4$, where

~~~math
    B(z)=
     \begin{cases}
       z^2-1-2\ln z,&1/2\le z\le2,
       \\ 1+\ln4+z^2-4z,&0\lt z<1/2.
     \end{cases}
~~~

For $x\le m$ integrate $t-x$ from $x$ to $m$. For $m\le x\le 2m$ integrate $x-t$ from $m$ to $x$. Both give the first formula. For $x>2m$ split at $x/2$, using $t$ and then $x-t$.

On $[1/2,2]$ the ratio $B(z)/(1-z)^2$, continued at one, equals

~~~math
        \int_0^1 2(1-u)\big(1+(1+u(z-1))^{-2}\big)\,du
~~~

by Taylor's formula. It is decreasing. On $(0,1/2)$ the derivative of the ratio is $2(\ln4-1-z)/(1-z)^3$. The global maximum is therefore $1+1/(2-\ln4)$ at $z=\ln4-1$. Since $\mathbb E(1-z)^2=4V$, this proves the upper estimate.

## The prime cycle

Let $p$ be an odd $n$-bit prime and use the first $n$ powers of $x$ of order at least $n$. For all sufficiently large inputs,

~~~math
 \boxed{\displaystyle
        D\asymp V,\qquad
        V\gg\frac hn\gg\frac{m_x(n)}n
                      \gg\left(\frac{\ln\ln n}{\ln n}\right)^3,}      \tag{2}
~~~

where $`m_x(n)`$ is the largest size of a set of positions with all binary sums distinct. In particular the sublinear error from the entropy comparison has disappeared in the comparison between $D$ and $V$.

To verify the scale, first observe that

~~~math
       \tfrac12(1-(1-1/n)^k)\le\Pr(X\le k)
                                   \le \frac{2k}{m_x(n)}.           \tag{3}
~~~

Indeed $`1-J_k`$ is the mean conditional entropy of a fresh bit from its noisy reading. An earlier occurrence of its position costs half a bit even after disclosing all other noise bits. For the upper bound use the [rotation argument](one-decision-for-almost-all-powers-on-a-single-word.md#the-remaining-finite-inequality) before replacing entropy by overlap. Add one test bit per position in a set with distinct sums. Their joint conditional entropy is at most the entropy of the noise since the reading and noise together determine all the test bits. The sum of the separate conditional entropies with every other test bit given is bounded by this joint entropy. Each cyclic rotation of a maximizing set splits at the wrap into two sets with distinct sums. Sum over the rotations and use the noise entropy bound $k$.

Average the upper bound in (3) with weights $(1-q)q^k$. This gives $`1/2\le 2q/((1-q)m_x(n))`$, so $`h\ge m_x(n)/4`$. Also $`\mathbb E X=\lim_k H_k\le\log_2 p\le n`$ and Jensen gives $h\le n/\ln2$. The [bound at every prime](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime) gives the last inequality of (2).

Now take $k=\lfloor h/4\rfloor$. On $X\le k$ we have $q^X\ge e^{-1/4}$. The lower bound in (3) gives this event probability $\gg h/n$. Hence $V\gg h/n$. Finally $(1-r)^{1/4}\ll h^{-1/4}=o(h/n)$ uniformly by the lower bound just proved for $h$. This absorbs the error in (1) and proves (2).

## The Tauberian conclusion

At these prime inputs we have, with absolute constants,

~~~math
        D\asymp \mathbb E\min\left(1,(X/h-\ln2)^2\right).             \tag{4}
~~~

This follows from (2) since $`|e^{-t}-1/2|\asymp\min(1,|t-\ln2|)`$ for $t\ge0$. In particular if $D$ is small, the ordinary marginal information changes from near one to near zero inside a short **relative** interval. For $`0<\eta<\ln2`$,

~~~math
  1-J_{\lfloor h(\ln2-\eta)\rfloor}
              +J_{\lceil h(\ln2+\eta)\rceil}\ll D/\eta^2 .           \tag{5}
~~~

The two events in the left side lie outside the indicated open interval, so (4) applies. Conversely if $X/h$ tends to $\ln2$ in probability then $D\to0$ by boundedness.

Uniform exponential growth for ordinary binary subset sums is equivalent to the following positive margin. It suffices to test multipliers of order greater than $p^{1/3}$.

~~~math
       \boxed{\displaystyle
          A(q)=1/2\quad\Longrightarrow\quad A(q^2)\ge1/4+c}          \tag{6}
~~~

Here $c>0$ must be absolute for all sufficiently large $n$. Equivalently one can ask for an absolute positive lower bound on $D$. Uniform growth gives $`m_x(n)\gg n`$ by [shattering](a-common-erasure-experiment-at-the-critical-sample-size.md#what-uniform-exponential-growth-would-imply), which suffices by (2).

Conversely if growth fails take the [long prime inputs](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth) of order greater than $p^{1/3}$ and put $Q=nH/\ln2$, where here $H$ is the positive log Mahler measure tending to zero. We have $Q\to\infty$ and $Q=o(n)$. The [sampling law](the-entropy-of-samples-with-several-independent-positions.md#the-sampling-law) gives $`H_{\lfloor tQ\rfloor}/Q\to\min(t,1)`$ at each fixed $t>0$. By monotonicity of $`J_k`$, taking secants on either side of $t$ gives $`J_{\lfloor tQ\rfloor}\to1`$ for $`t<1`$ and zero for $t>1$. Thus $X/Q\to1$ in probability. For each fixed $u>0$ we get $A(e^{-u/Q})\to e^{-u}$ by bounded convergence in probability. Bracketing $\ln2$ by two such $u$ shows $Q/h\to\ln2$ and hence $V\to0$. This proves the equivalence.

For each individual list of powers, (3) already forces some mass of the transition early. The unresolved issue is to get a fixed amount of mass away from the center when $h/n$ is small. The last bound in (2) tends to zero and does not prove (6).

## Two finite polynomials at the same argument

For the prime cycle the comparison has a version using only $0,\ldots,n$ draws. Define

~~~math
 \begin{aligned}
   A_n(t)&=1-(1-t)\sum_{k=0}^{n-1}(H_{k+1}-H_k)t^k,
   \\ B_n(t)&=1-(1-t)\sum_{k=0}^{n-1}(P_{k+1}-P_k)t^k .
 \end{aligned}
~~~

Both are probability generating polynomials by concavity of the entropy sequences. The signed-pair polynomial can have a constant term since the pair weight can be zero. For the ordinary polynomial $`A_n(t)=\mathbb E t^{Y}`$ with $Y=\min(X,n)$. Use its **own** unique root $`0<s<1`$ of $`A_n(s)=1/2`$, and write $b=1/\ln(1/s)$. Uniformly for all sufficiently large inputs,

~~~math
 \boxed{\displaystyle
   \frac12-B_n(s)\asymp A_n(s^2)-\frac14
                      \gg\frac bn\gg
                        \left(\frac{\ln\ln n}{\ln n}\right)^3 .}      \tag{7}
~~~

Thus a positive constant on either side of the comparison is necessary and sufficient for uniform growth. The signed-pair test evaluates both polynomials at exactly the same argument. The ordinary test uses just one polynomial.

Indeed put $`W=\mathop{\mathrm{Var}}(s^Y)`$. Both bounds (3) still hold with $Y$ in place of $X$, including for $k\ge n$. The proof of (2) therefore gives $W\gg b/n$, $`m_x(n)/4\le b\le n/\ln2`$ and $(1-s)^{1/4}=o(W)$. For $k\ge0$ put $`d_k=P_{\min(k,n)}-H_{\min(k,n)}`$. Telescoping gives the exact identity

~~~math
       s(1/2-B_n(s))=(1-s)^2\sum_{k\ge1}s^k d_k .                  \tag{8}
~~~

For $k\le n$ the lower bound by triangular weights above remains true with two independent copies of $Y$, since capping can only decrease the positive part above $k$ and leaves the other positive part unchanged. For $k>n$ the triangular weights vanish and $`d_k=d_n\ge-Cn^{3/4}`$. Thus (8) is at least

~~~math
            \frac{s}{3}\mathop{\mathrm{Var}}(s^{Y/2})-O((1-s)^{1/4})
                \ge \frac{s}{12}W-O((1-s)^{1/4}).
~~~

The last step uses that squaring on $[0,1]$ is $2$-Lipschitz, applied to two independent copies. This proves the lower comparison.

For the upper bound in (8), the terms at $k>n/2$ contribute at most

~~~math
      (1-s)^2\sum_{k>n/2} k s^k
               \ll (1+n/b)e^{-n/(2b)}\ll b/n\ll W .
~~~

For $k\le n/2$ the two upper bounds on $`P_k-H_k`$ hold with $Y$ since $2k\le n$. Split at $m=b\ln2$, using the first bound for $k\le m$ and the second for $k>m$. Fix $Y=y$. If $y\le m$, the cost is at most $(1-s)^2(m-y)^2$, by summing $k-y$ for $`y<k\le m`$. If $y>m$ it is at most $(1-s)^2(y-m)^2$, by summing $y-k$ for $`m<k<y`$. In either case it is also at most one by the cap $k$. Consequently the cost is

~~~math
       \ll \min(1,(y/b-\ln2)^2)\ll(s^y-1/2)^2 .
~~~

Averaging proves (7) since $s\to1$ uniformly.

Finally uniform growth gives $`m_x(n)\gg n`$, enough for a fixed margin in (7). On the failure inputs used for (6), $Q=o(n)$ implies $Y/Q\to1$ in probability too. The same bracketing now gives $Q/b\to\ln2$ and $W\to0$. This proves the asserted equivalence. The cutoff is finite at each prime. The needed margin must hold across unbounded prime sizes.
