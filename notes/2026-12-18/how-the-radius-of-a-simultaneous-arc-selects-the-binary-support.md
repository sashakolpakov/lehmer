# How the radius of a simultaneous arc selects the binary support

Let $p$ be prime, $x\ne0$ modulo $p$, and $n$ any positive width. At the **original** multiplier set

~~~math
 \begin{aligned}
    Y&=\sum_{i=0}^{n-1} X_i x^i,\qquad
       A=-\ln\max_y\Pr(Y=y),\qquad S=\ln|\mathrm{supp}\,Y|,
    \\ \mathcal B(r)&=\{\xi\in\mathbb F_p:
           \|\xi x^i/p\|_{\mathbb R/\mathbb Z}\le r\quad(0\le i\lt n)\},
    \qquad D(r)=\ln\frac{p}{|\mathcal B(r)|}.
 \end{aligned}
~~~

The $X_i$ are independent fair bits. Write $a=A/n$, $g=S/n$, $L_a=\ln(1/a)$ and assume $a$ is sufficiently small. All constants are absolute.

**Theorem.** Two radii recover two different statistics of the binary distribution.

~~~math
 \boxed{\displaystyle
      D(\sqrt a)=A+O\left(A\frac{\ln L_a}{L_a}\right),\qquad
      D(g)=S+O\left(A\frac{\ln L_a}{L_a}\right).}                      \tag{1}
~~~

One can replace $a$ and $g$ by each other in the arguments of $D$. In particular the loss in log cardinality upon shrinking the arc from $\sqrt g$ to $g$ is $S-A+O(A\ln L_a/L_a)$. At any fixed $0<r<1/2$,

~~~math
             D(r)+S\le 2A+O_r\left(A\frac{\ln L_a}{L_a}\right).         \tag{2}
~~~

The estimates are uniform as the prime, width and multiplier vary. Compare the [general digit bound](../2026-12-16/simultaneous-approximation-of-every-binary-generator-from-its-subset-sums.md), which gives $D(g)\ll S\ln(1/g)$.

## The full range of small radii

Use the relation lattice $`\Lambda=\{z\in\mathbb Z^n:\sum_i z_i x^i=0\bmod p\}`$ and Euclidean covolumes in real spans. Put

~~~math
 B_t=\min_{M\subseteq\Lambda}
          \big(\ln\det M+(n-\mathrm{rank}\,M)t\big),\qquad
 u=\ln\sqrt2,\quad B=B_u,\quad b=B/n,\quad L=\ln(1/b).
~~~

Take $\det 0=1$, and write $M_t$ for the greatest-rank minimizer, $k_t$ for its codimension, $E_t$ for the orthogonal complement of its span. In the following estimates $R=B\ln L/L$. The [peak and support asymptotics (3) and projection bound (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support) give

~~~math
 A=B+O(R),\qquad S=B_{L/2}+O(R),\qquad
 k_t\ll B/L,\qquad \|\mathrm{proj}_{E_t}e_i\|^2\le8b \quad(t\ge u).     \tag{3}
~~~

The last two bounds use nesting. Small $a$ ensures small $b$ by [the general comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). In particular $b\asymp a\asymp g$.

For every $0<r\le 2\sqrt b$ we have

~~~math
         \boxed{\displaystyle D(r)=B_{\max(u,\ln(\sqrt b/r))}+O(R).}    \tag{4}
~~~

The same estimate holds if we count only those $\xi$ whose centered real lifts of all the phases lie in $E_t$, for $t=\max(u,\ln(\sqrt b/r))$. Thus a single system of exact real linear equations retains the log count up to $O(R)$. The function $B_t$ is $O(B/L)$-Lipschitz on $[u,\infty)$ by (3). This proves (1) from (4), including the exchange of $a$ and $g$ since $g\le 2b$ by the general comparison.

## Packing frequencies in a single subspace

For every $t\ge u$ and $0<r<1/2$ we prove

~~~math
        D(r)\le B_t+k_t\big(\ln(\sqrt b/r)-t\big)+O(R).                \tag{5}
~~~

In fact we use only lifts in $E_t$. Write $M=M_t$, $E=E_t$, $k=k_t$. The dual lattice $`\Lambda^*`$ consists of integer shifts of the frequency vectors $(\xi x^i/p)_i$. We have

~~~math
            \det(\Lambda^*\cap E)=\frac{\det M}{p}.
~~~

Indeed $M$ is primitive in $\Lambda$ by minimality. Projecting $\Lambda$ onto $E$ gives a lattice of determinant $p/\det M$, and its dual within $E$ is $`\Lambda^*\cap E`$.

Take a centered Gaussian in $E$ of scalar standard deviation
$\sigma=r/(C\sqrt{bL})$ for a sufficiently large absolute $C$. Round each ambient coordinate to the nearest multiple of $r/2$, keeping the integer index $Z_i$ of that multiple. By (3) the coordinate variance is at most $8b\sigma^2$, hence

~~~math
          \Pr(|Z_i|\ge j)\le 2e^{-6Lj^2}\qquad(j\ge1).
~~~

Each index has Shannon entropy $O(b^2)$ in nats. For instance compare with the distribution proportional to $e^{-3L|j|}$ on $\mathbb Z$, using nonnegativity of relative entropy. The joint entropy is therefore $O(nb^2)$. One cell has Gaussian probability at least $\exp(-O(nb^2))$ and so has $k$-volume in $E$ at least

~~~math
                  (\sqrt{2\pi}\sigma)^k \exp(-O(nb^2)).
~~~

Some translate in $E$ contains at least this volume divided by $`\det(\Lambda^*\cap E)`$ lattice points, by averaging over a fundamental domain. Subtract one of them from all of them. The differences lie in $E\cap[-r/2,r/2]^n$ and represent distinct frequencies, since differences of points in the translated cell have each coordinate smaller than one in absolute value. This also works with volume one when $k=0$. Taking logarithms gives

~~~math
       D(r)\le\ln\det M+k\ln(\sqrt b/r)+O(k\ln L+nb^2),
~~~

which proves (5). For (2) use $t=u$ in (5) and add $S\le B+k_u(L/2-u)+O(R)$ from (3). More generally for $\sqrt b\le r<1/2$ the same computation gives

~~~math
      D(r)\le B-\left(1-\frac{2\ln(1/r)}{L}\right)(S-B)+O(R).
~~~

## Counting all possible lifts

First suppose $r\le 2\sqrt b$. Independently retain each site with probability $1/L$, obtaining a mask $I$, and write $A_I$ for the negative log peak on that mask. Orthogonality for two independent copies gives

~~~math
       e^{-A_I}\ge\frac1p\sum_{\xi\in\mathbb F_p}
              \prod_{i\in I}\cos^2(\pi\xi x^i/p)
             \ge e^{-D(r)}\exp(-C|I|r^2).
~~~

Average after taking logarithms. The [random mask estimate (1)](retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) gives

~~~math
                 D(r)\ge\mathbb E A_I-Cnr^2/L\ge B-O(R).
~~~

This proves the lower bound in (4) through $\ln(\sqrt b/r)\le 2\ln L$, by (3).

For smaller radii put $t=\ln(\sqrt b/r)>2\ln L$, $\sigma=e^t/\sqrt L$, $v=t-\ln L-C_0$ with a sufficiently large absolute $C_0$, so $v\ge u$. Write $`\Theta_D(s)=\sum_{y\in D}e^{-\|y\|^2/(2s^2)}`$ for lattice Gaussian sums. The characteristic function of the centered integer Gaussian with weights proportional to $e^{-j^2/(2\sigma^2)}$ at a phase $z$ in turns is at least $`e^{-2\pi^2\sigma^2\|z\|_{\mathbb R/\mathbb Z}^2}`$. This follows from Poisson summation by pairing opposite translates around the closest integer. Thus orthogonality and restriction to the arc give

~~~math
     \frac{\Theta_\Lambda(\sigma)}{\Theta_{\mathbb Z}(\sigma)^n}
       \ge \exp(-D(r)-2\pi^2 n\sigma^2r^2)
       = \exp(-D(r)-2\pi^2 B/L).                                      \tag{6}
~~~

Let $M=M_v$, $k=k_v$ and let $\Gamma$ be the orthogonal projection of $\Lambda$ off $M$. Both $`e^v M^*`$ and $e^{-v}\Gamma$ are weakly stable, meaning every sublattice has determinant at least one. These facts follow by testing the minimum with sublattices of $M$ and with lifts from the projection, respectively. The [weakly stable Gaussian and projection estimates (2)–(3)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) give

~~~math
 \begin{aligned}
  \Theta_\Lambda(\sigma)
     &\le\Theta_M(\sigma)\Theta_\Gamma(\sigma),
  \\ \Theta_M(\sigma)
     &=\frac{(\sqrt{2\pi}\sigma)^{n-k}}{\det M}
             \Theta_{e^v M^*}\left(\frac{e^v}{2\pi\sigma}\right)
       \le \frac{(\sqrt{2\pi}\sigma)^{n-k}}{\det M}\exp(O(nb^2)),
  \\ \ln\Theta_\Gamma(\sigma)&\ll k\ln L .
 \end{aligned}
~~~

Indeed $\sigma/e^v=e^{C_0}\sqrt L$. At the reciprocal scale divided by $2\pi$ the weakly stable estimate costs $O(b^2)$ per dimension by the choice of $C_0$. At the direct scale it costs $O(\ln L)$ per dimension. Since $\Theta_{\mathbb Z}(\sigma)\ge\sqrt{2\pi}\sigma$, (6) gives

~~~math
      D(r)\ge\ln\det M+k t-O(R)\ge B_t-O(R).
~~~

Together with (5) this proves (4), including the statement on exact lifts.

## One common set for many dilates

Write the width as a subscript and fix $0\le h\le n$. There is no need to shrink the radius for a growing number of summands. Take $F=\mathcal B_{n+h}(\sqrt b)$, using $b$ at width $n$, and form

~~~math
          U=\bigcup_{j=0}^{h} x^j(F\cup(-F)).
~~~

Then for every integer $m\ge1$, the sum of $m$ copies of $U$ satisfies

~~~math
      \boxed{\displaystyle
          \ln\frac{|mU|}{|F|}
              \ll B\left(\frac hn+\frac{\ln L+\ln m}{L}\right).}         \tag{7}
~~~

In particular $h=o(n)$ and $\ln m=o(L)$ allow all choices of shifts and signs with an $o(A)$ increase in log size. At the same time $\ln(p/|F|)=A+o(A)$ in that regime.

Indeed the interval cost $B_u(w)$ is nondecreasing and concave in width by [submodularity and translation](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field). Thus $B\le B_u(n+h)\le (1+h/n)B$, and the corresponding per-site cost lies in $[b/2,b]$. Applying (4) at that width gives

~~~math
                   \ln(p/|F|)=B_u(n+h)+O(R).
~~~

The containment $mU\subseteq\mathcal B_n(m\sqrt b)$ follows from the triangle inequality. For $m\sqrt b<1/4$ use the mask argument preceding (6) at width $n$, now retaining with probability $1/(m^2 L)$. The expected cosine loss is still $O(B/L)$, giving

~~~math
               D_n(m\sqrt b)\ge B-O\big(B(\ln L+\ln m)/L\big).
~~~

For $m\sqrt b\ge1/4$ the same lower bound is trivial since $\ln m\ge L/2-\ln4$. Subtraction proves (7).

The estimates allow the log counts $D(\sqrt a)$ and $D(g)$ to be sublinear at growing widths. A uniform positive lower bound for $S/n$ at $n=\lceil\log_2 p\rceil$ and order at least $n$ remains open.
