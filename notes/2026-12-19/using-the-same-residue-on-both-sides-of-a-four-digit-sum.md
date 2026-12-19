# Using the same residue on both sides of a four-digit sum

At the selected small-rate words, **every** coprime pair satisfies the dimension-scale lower bound at short Abel lengths. In particular the [test by disjoint deficient pairs](calibrating-the-abel-mean-with-coprime-rational-bases.md#a-finite-obstruction-using-disjoint-pairs) can be replaced by a single prescribed pair. We may use the consecutive integers $n,n-1$ at bit length $n$. The degree, a list of bases and the factorization of a collision can all be omitted from the finite test.

The point is to search for a scale with a small **increment** in the entropy deficit for the given pair. We then use both words in the same residue at that scale. Their sum recovers this residue by coprimality. The argument permits substantial nonuniformity of the residue itself.

## A test in the prime field

Assume failure of uniform exponential growth and use the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). At the prime $p$ of bit length $n=2^j$, write $B$ for the distinct subset sums on $1,y,\ldots,y^{n-1}$. Use natural logarithms. The dot denotes scalar multiplication. Put

~~~math
 S=\ln|B|,\qquad \rho=S/n,\quad T=\ln(1/\rho),\qquad
 m=\min\{1\le k\le n:\ln|B+2^k\cdot B|\ge3S/2\},\qquad
                 \widehat d=\frac{S}{2m\ln 2}.
~~~

For any coprime positive integers $a,b$ put

~~~math
     f_{a,b}(l)=\ln|b^l\cdot B+a^l\cdot B|-S.
~~~

**Theorem 1.** On the selected sequence, uniformly for all coprime pairs with $\ln(ab)=o(jT\rho^{-1/3})$,

~~~math
              f_{a,b}(1)\ge\widehat d\,(\ln(a+b)-o(1)).               \tag{1}
~~~

In particular

~~~math
 \boxed{\displaystyle
       \ln |(n-1)\cdot B+n\cdot B|
                       \ge S+\frac{S}{2m\ln2}(\ln(2n-1)-o(1)).}      \tag{2}
~~~

Set $N=2\lceil m/j\rceil$, $f=f_{n,n-1}$ and, for $2\le M\le N$, put

~~~math
      \mathcal A(M)=\frac1M\sum_{l=1}^{N-1}(1-1/M)^{l-1}
                                \left(f(l)-\frac lN f(N)\right).
~~~

For every $2\le M_0=o(T\rho^{-1/3})$,

~~~math
       \boxed{\displaystyle
               \inf_{2\le M\le M_0}\mathcal A(M)
                          \ge (\ln2-o(1))\widehat d .}                \tag{3}
~~~

In particular $M_0=\rho^{-1/3}$ works. The same estimate with the original endpoint $N$ and degree $d$ of the [calibrated list](calibrating-the-abel-mean-with-coprime-rational-bases.md#the-finite-test) holds for **all** its pairs through $M_0=\rho^{-1/3}$. Thus for any fixed positive deficit in that test there are eventually no deficient pairs on the selected sequence.

For a sufficient positive target one can now ask for an absolute $\delta>0$ such that at every sufficiently large width with sufficiently small rate in the [finite near-minimum range](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#what-would-prove-uniform-growth), whenever the scalar crossing exists,

~~~math
        \ln |(n-1)\cdot B+n\cdot B|
                       \le S+\frac{S}{2m\ln2}(\ln(2n-1)-\delta).
~~~

Equivalently for this test one can work with digits $0,n-1,n,2n-1$ at each position. An alternative sufficient target is a deficit of $\delta\widehat d$ below $\widehat d\ln2$ at any one Abel length in (3). The proof below shows the obstruction that each such target has to overcome.

## A quantitative lower bound for arbitrary coprime scalars

For the proof let $\beta$ be the lifting unit, $d$ its degree, $O=\mathbb Z[\beta]$ and

~~~math
  Q=2S-\ln|B+y^n\cdot B|,\qquad \lambda=S/d,\qquad
               \Omega=d+Q\rho/T+\sqrt{dQ\rho}.
~~~

We use the [selected scales and volume estimate (3)](a-rational-base-with-a-larger-first-crossing-abel-mean.md#the-test-in-the-prime-field) and the degree bound,

~~~math
 \begin{aligned}
     &\ln n=o(\lambda),\qquad \lambda\ll j^2(\ln j)^2,\qquad
       Q\ll S/j,\qquad d\ll Q\rho^{1/3}/T,
     \\ &\Omega/S\ll \rho^{1/3}/(jT),\qquad
       \rho\gg(\ln j/j)^3,\qquad j\gg T\rho^{-1/3}.
 \end{aligned}                                                       \tag{4}
~~~

Indeed the bound on $\Omega/S$ follows by replacing $d$ in its three terms using the first line. Also $T\ll\ln j$ by the lower bound on $\rho$.

**Theorem 2.** For all positive coprime $a,b$ with $\ln(ab)\le\lambda/2$,

~~~math
 \boxed{\displaystyle
 f_{a,b}(1)\ge d\ln(a+b)-
           O\left(\frac{d\Omega}{S}
                      \left(\ln(ab)+\ln(2S/\Omega)\right)\right).}    \tag{5}
~~~

There is no averaging over the choice of the scalars. We use the native reading in $O$ throughout. It gives the same counts, since the log of a nonzero norm of a difference is at most $d\ln(2nab)+n\ln M(\beta)=o(n)$ in this range.

### Compression with the cost of the omitted coordinates

Take a nonempty class of $B$ modulo $tO$ with $\ln t\le\lambda/2$. Subtract one point and divide by $t$ to obtain a set $X\subset O$. Use the [common rational basis and projected count (4)–(5)](a-rational-base-with-a-larger-first-crossing-abel-mean.md#bounds-in-all-coordinate-projections). Keeping the cost of the $r$ omitted coordinates explicit gives, on projection to any $d-r$ coordinates,

~~~math
             \ln|\pi X|\le (d-r)(\lambda-\ln t)
                                   +O(\Omega+r\ln(2d)).               \tag{6}
~~~

Indeed the omitted vectors have lengths $`O(\sqrt d\,e^{-\lambda})`$ in the width-$`n`$ Lewis norm. Their span meets $O$ in a lattice of log covolume at most $-r\lambda+O(r\ln(2d))$. The inverse image of any rank-$`s`$ lattice in the projected lattice has rank $r+s$, hence negative log covolume at most $(r+s)(\lambda+O(\Omega/d))$ by the cited bound (4). Orthogonal disintegration and scaling lengths by $t$ in the quotient now give negative log covolume at most

~~~math
               s(\lambda-\ln t)+O(\Omega+r\ln(2d)).
~~~

Use the lattice ball bound in dimension at most $d$ as there. Its $O(d)$ error is absorbed by $\Omega$.

Put $r=\lceil C\Omega/\lambda\rceil$ for a sufficiently large absolute $C$. We have $r=o(d)$ and $r/d\ll\Omega/S$, since $\Omega\ge d$ and $d/\lambda\to\infty$ by (4) and $S=n\rho$. We claim that for any two such divided classes $X,Y$, of possibly different moduli, if $|X|\ge\exp(S-d\ln t-d/50)$, then

~~~math
    \ln|X+Y|\ge d\ln\big(|X|^{1/d}+|Y|^{1/d}\big)
                         -O\left(\frac{d\Omega}S\ln(2S/\Omega)\right).
                                                                         \tag{7}
~~~

Here only the first class needs a size hypothesis. To see this, use the [simultaneous coordinate compressions](a-rational-base-with-a-larger-first-crossing-abel-mean.md#almost-full-dimension-in-the-sum-of-two-classes) after clearing denominators in the common basis. The two resulting integer downsets $X',Y'$ retain the cardinalities and do not increase the sumset or any coordinate projection. In $X'$ the number of points having at least $r$ zero coordinates is at most

~~~math
           2^d\exp\big((d-r)(\lambda-\ln t)+O(\Omega+r\ln(2d))\big)
                                             \le |X|/2 .
~~~

This follows from (6) since $\lambda-\ln t\ge\lambda/2$, $\ln d=o(\lambda)$ and $C$ is large. Thus some $d-r$ coordinates are simultaneously positive on a subset of cardinality at least $|X|/(2\binom dr)$. Add the unit cell shifted down by one on those coordinates to that subset, and add the ordinary unit cell to $Y'$. In the sum the downward shift is absorbed by $X'$ on the indicated coordinates. The other coordinates require at most $2^r$ translates of $X'+Y'$ thickened by the unit cell. Brunn–Minkowski gives

~~~math
       2^r|X+Y|\ge
          \left(\left(\frac{|X|}{2\binom dr}\right)^{1/d}
                          +|Y|^{1/d}\right)^d .
~~~

The log loss is $O(r\ln(2d/r))$, proving (7). Without the size hypothesis, the trivial lower bound $\max(|X|,|Y|)$ costs at most $d\ln 2$ relative to the main term of (7).

### Passing to a common residue

Let $V$ be uniform on the distinct native values of $B$. For any positive integer $s$ write

~~~math
                   E(s)=d\ln s-\mathsf H(V\bmod sO)
~~~

with discrete Shannon entropy in natural units. At $r=0$ in (6) the class size bound gives $E(s)\ll\Omega$ whenever $\ln s\le\lambda/2$.

First assume $ab>1$. Set $w=\lfloor\lambda/(2\ln(ab))\rfloor\ge1$. At some $0\le i<w$, with $t=(ab)^i$,

~~~math
          E(tab)-E(t)\le E((ab)^w)/w\ll \Omega\ln(ab)/\lambda.         \tag{8}
~~~

Indeed $E(1)=0$ and we average successive differences. For $a=b=1$ take $t=1$, with the difference zero.

Write $Z=V\bmod tO$. For each possible $Z=z$ choose one representative $v_z$ and put

~~~math
            B_z=\{(v-v_z)/t:v\in B,\ v\equiv v_z\bmod tO\}.
~~~

Use both inputs from this **same** class. Their outputs recover $z$ since modulo $tO$ they are $(a+b)z$ and $\gcd(a+b,t)=1$. Conditional on $Z=z$, let $U,W$ be independent uniform choices in $B_z$. Let $A=U\bmod aO$, $D=W\bmod bO$. Given $z,A,D$ divide the corresponding translated classes in $B_z$ by $a,b$ to get $X,Y$ respectively. They are precisely divided classes of the original $B$ at moduli $ta,tb$.

For fixed $z$, the sums $bU+aW$ recover both $A,D$ by coprimality. Inside the specified classes the number of possible sums is $|X+Y|$, by subtracting fixed representatives and dividing by $ab$. Thus partitioning the image by $z,A,D$ and applying the entropy lower bound for a log sum gives

~~~math
 f_{a,b}(1)+S\ge
 \mathsf H(Z)+H_a+H_b+\mathbb E\ln|X+Y|,
 \quad H_a=\mathsf H(A\mid Z),\qquad H_b=\mathsf H(D\mid Z).          \tag{9}
~~~

Explicitly, for disjoint nonempty sets of sizes $s_i$ and any probability vector $p_i$, their union has log size at least $\mathsf H(p)+\sum_i p_i\ln s_i$. Use the joint law of the three labels and conditional independence of $A,D$.

The law of the selected class modulo $taO$ is exactly its probability under uniform $V$. Thus the probability that $X$ fails the size hypothesis in (7) is at most $e^{-d/50}$ by counting the at most $(ta)^d$ residue classes. By the trivial alternative following (7), this costs at most $d(\ln2)e^{-d/50}$ in expectation, absorbed by the error there. Moreover

~~~math
      \mathbb E\ln|X|=S-\mathsf H(Z)-H_a,\qquad
      \mathbb E\ln|Y|=S-\mathsf H(Z)-H_b.
~~~

Use (7) in (9) and apply Jensen to the convex function $(x,y)\mapsto d\ln(e^{x/d}+e^{y/d})$. We obtain

~~~math
      f_{a,b}(1)\ge d\ln(e^{H_a/d}+e^{H_b/d})
                          -O\left(\frac{d\Omega}S\ln(2S/\Omega)\right).
~~~

Finally $d\ln a-H_a=E(ta)-E(t)$, and likewise for $b$. The sum of these two nonnegative deficits is at most $E(tab)-E(t)$. Indeed, on a **single** input in $B_z$ the residues modulo $aO,bO$ together give its residue modulo $abO$, whose conditional entropy is at most the sum of their separate conditional entropies. The two marginal laws are the ones defining $H_a,H_b$. Equation (8) now proves (5).

## Returning to ordinary counts

The [two-coefficient formula (2)](the-abel-excess-from-a-congruence-on-the-cyclotomic-factors.md#statement) and [bound on the correction](averaging-all-strides-to-bound-the-cyclotomic-correction.md#the-bound-at-the-first-crossing) give

~~~math
       f_{2,1}(l)=\min(S,dl\ln2)+O(\Omega)
                                  \qquad(1\le l\le 2\lambda).
~~~

Indeed the norm restriction is satisfied since $d\lambda=S=o(n)$. This ensures that $m$ exists and $2md\ln2=S+O(\Omega)$ by considering both sides of the crossing. Consequently $\widehat d/d=1+O(\Omega/S)$. Replacing $d$ by $\widehat d$ in the main term of (5) costs at most the displayed error there.

By (4), if $\ln(ab)=o(jT\rho^{-1/3})$ then $\ln(ab)=o(\lambda)$ and $(\Omega/S)\ln(ab)=o(1)$. This gives (1), hence (2).

For $a=n$, $b=n-1$, let $w$ be an integer with

~~~math
                    M_0=o(w),\qquad w=o(T\rho^{-1/3}).
~~~

We have $N=2\lceil m/j\rceil\gg T\rho^{-1/3}$, so $w=o(N)$. Since these bases are coprime, (1) applies to $a^l,b^l$ uniformly for $1\le l\le w$. As $w/n\to0$,

~~~math
 \begin{aligned}
         f(l)&\ge\widehat d\big(l\ln n+\ln 2-o(1)\big),

         \\ f(N)/N&\le S/N\le \widehat d\ln n .
 \end{aligned}
~~~

For the calibrated list of the [coprime base test](calibrating-the-abel-mean-with-coprime-rational-bases.md#choosing-the-list-and-controlling-all-its-moduli), now take its even $N\asymp\sqrt\lambda$ and $M_0=\rho^{-1/3}$. By its (5) and (12) we have $N\gg T\rho^{-1/3}$ and $M_0\Omega/(Nd)=o(1)$. Thus we can choose $M_0=o(w)$ with $w=o(Nd/\Omega)$. For this choice all the tested pairs of powers satisfy $l\ln(ab)=o(S/\Omega)$ by the calibration $\ln a,\ln b=\lambda/N+o(1/N)$. In particular $l\ln(a/b)=o(1)$ uniformly. Applying (5) directly, with $f=f_{a,b}$, gives

~~~math
              f(l)\ge d\big(l\ln a+\ln 2-o(1)\big),\qquad
                         f(N)/N\le S/N\lt d\ln a .
~~~

Both estimates are uniform over **all** pairs, with $a>b$ in the list. The same argument works for every $M_0=o(Nd/\Omega)$ with $M_0\ge2$.

In either application write $g(l)=f(l)-lf(N)/N$. Its [partial sums](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence) through $N-1$ are nonnegative by subadditivity for the automorphism $a/b$ of the prime field. The two bases are nonzero modulo $p$ and $-B$ is a translate of $B$. Through $w$ the partial sums are at least $l(\ln2-o(1))d$ by the preceding lower bounds. Partial summation at $z=1-1/M$ therefore gives

~~~math
          \mathcal A(M)\ge(\ln2-o(1))d
              \frac1{M^2}\sum_{l=1}^w l z^{l-1}
             =(\ln2-o(1))d\big(1-z^w(1+w/M)\big).
~~~

As $w/M_0\to\infty$ the factor tends to one uniformly. This proves (3) and the assertion for the entire calibrated list.

### The margin for the fixed base two

Put $N_2=2m$. At every $k\ge1$ with $k\ln2\le\lambda/2$, (5) gives

~~~math
    f_{2,1}(k)-\frac{k}{N_2}f_{2,1}(N_2)
       \ge d\ln(1+2^{-k})
         -O\left(\frac{d\Omega}{S}\left(k+\ln(2S/\Omega)\right)\right).
~~~

Indeed $f_{2,1}(N_2)/N_2\le\widehat d\ln2$. In particular

~~~math
     f_{2,1}(k)-\frac{k}{N_2}f_{2,1}(N_2)
        \ge(1-o(1))d\ln(1+2^{-k})
                   \qquad\text{if }2^k\rho^{2/3}/T=o(1).
~~~

To see this, $k=O(T)$ and $\Omega/S\ll\rho^{2/3}/T^2$ by (4). Use monotonicity of $x\ln(2/x)$ at small $x$ to bound the error by $O(d\rho^{2/3}/T)$. This extends the [initial range](a-strict-lower-bound-at-the-four-digit-crossing.md#the-bound). It is a one-sided estimate. In particular it does not contradict the known upper bounds for the full Abel mean, and uniform growth remains open.
