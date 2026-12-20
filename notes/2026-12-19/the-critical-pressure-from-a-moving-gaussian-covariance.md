# The critical pressure from a moving Gaussian covariance

We prove the sparse walk bound on an angular grid without any bound on the number of roots in a cell or on their relative radial scales. The angular error may be much larger than the log measure. In particular **any fixed number of shrinking arcs** is allowed.

## The grid test

Let $\alpha$ be a nontorsion algebraic unit. Select $r$ contracting conjugates, closed under complex conjugation, and put $h=\sum_z -\ln|z|>0$. For a positive integer $m$ assign each selected root to its nearest grid angle $2\pi b/m$, and put $h_b=\sum_{z\text{ in cell }b}-\ln|z|$. Measure distances in radians on the circle. Define

~~~math
 \beta=m\left(\max_z\mathop{\mathrm{dist}}(\arg z,2\pi b(z)/m)
                         +3\max_b h_b\right).
~~~

We use only sufficiently small $\beta$, so there are no ties, the assignment respects conjugation and $3h\le\beta$. The grid, the number of occupied cells and $r$ may all vary.

**Theorem.** There is an absolute $C$ such that, for sufficiently small $\beta$ and all sufficiently large $n$ at the given unit and grid, one can randomly choose a list of $l$ exponents in $[0,n)$ with repetitions allowed such that

~~~math
 \boxed{\begin{aligned}
       l &\le \frac{Cnh}{\ln(1/\beta)},
       \\ -\ln\max_y\Pr\left(\sum_{i=1}^l \sigma_i\alpha^{j_i}=y\right)
                &\ge nh\left(1-\frac{C}{\ln(1/\beta)}\right)
                 \qquad\text{for every fixed list of signs.}
 \end{aligned}}                                                      \tag{1}
~~~

For the [exponential cosine pressure](the-critical-pressure-and-the-decay-of-a-character.md#one-set-for-all-choices-of-the-powers), uniformly for $t\ge0$,

~~~math
  \boxed{\displaystyle
      P_\alpha(t)\le (t-h)_+
                  + O\left(h\frac{\ln\ln(1/\beta)}{\ln(1/\beta)}\right).} \tag{2}
~~~

Thus as $\beta\to0$ we have $P_\alpha(h)=o(h)$. If $h\sim H=\ln M(\alpha)$, the limiting pressure divided by $H$ at $t=\lambda H$ is $`(\lambda-1)_+`$, locally uniformly for $\lambda\ge0$. Inverting the unit and reversing the powers gives the analogous result for expanding conjugates.

This includes the grid in the [bounded angular density argument](the-critical-pressure-for-bounded-angular-density.md#the-precise-hypotheses), since there $\max_b h_b=O(h/J)$ and $mh/J\to0$. It also removes the singularity condition in the [fixed cluster argument](the-critical-pressure-in-narrow-angular-clusters.md#several-clusters). Indeed suppose $h\to0$ and at most $k$ arcs of lengths at most $w\to0$ cover the selected roots, for fixed $k$. By pigeonholing the first $Q^k+1$ multiples of the vector of their centers in turns into $Q^k$ boxes, some $1\le m\le Q^k$ puts all the multiplied centers within $2\pi/Q$ of zero in radians. Take $Q\to\infty$ so slowly that $Q^k(w+h)\to0$. Then $\beta\le 2\pi/Q+Q^k(w+3h)\to0$. The same calculation permits growing $k$ if $k=o(\ln(1/(w+h)))$.

## Coordinates at the grid spacing

Use time $j/m$ for an integer exponent $j$. In a cell write

~~~math
    z=\exp(2\pi\mathrm i b/m)\exp(-(a_z+\mathrm i w_z)/m),
          \qquad \mu=mh=\sum_z a_z .
~~~

Use [continuous Gram coordinates](the-critical-pressure-in-narrow-angular-clusters.md#one-cluster-and-its-covariance) separately in each occupied cell. For its diagonal matrix $D$ with entries $a_z+\mathrm i w_z$, put

~~~math
    G=\int_0^\infty e^{-tD}\mathbf1\mathbf1^*e^{-tD^*}\,dt,\qquad
    A_b=G^{-1/2}D G^{1/2},\qquad v_b=G^{-1/2}\mathbf1.
~~~

The matrix $G$ is positive definite by linear independence of the distinct exponentials. Differentiation gives $`A_b+A_b^*=v_bv_b^*`$, with $`\|v_b\|^2=2mh_b`$ by taking traces. In a unitary triangularization the strictly upper entries of $A_b$ are those of $`v_bv_b^*`$ in the new basis, so their Hilbert–Schmidt norm is at most $2mh_b$. Including the diagonal yields $`\|A_b\|\le\beta`$.

Use the direct sum $A$ on the real Euclidean space of conjugation-compatible vectors, of dimension $r$. For a residue $s$ modulo $m$ put

~~~math
 v(s)=\mu^{-1/2}\big(e^{2\pi\mathrm i bs/m}v_b\big)_b,\qquad
 u_s(t)=e^{-tA}v(s),\qquad D(t)=e^{-tA}e^{-tA^*}.
~~~

Here and below the average over $s$ is uniform on all residues. Orthogonality and the trace identity give

~~~math
 \begin{aligned}
   \|v(s)\|^2&=2,\qquad A+A^*=\mu\,\mathbb E_s v(s)v(s)^*,
   \\ -D'(t)&=\mu\,\mathbb E_s u_s(t)u_s(t)^*,\qquad
   D(0)=I,\qquad \det D(t)=e^{-2\mu t}.
 \end{aligned}                                                       \tag{3}
~~~

In particular $`\|e^{-tA}\|\le1`$ for $t\ge0$. For $j\equiv s\bmod m$ the vector $u_s(j/m)$ is a fixed linear transform of the evaluations of $\alpha^j$ at all selected conjugates. Equality of signed readings implies equality of the corresponding vector sums.

## One random exponent

Write $\varphi_V$ for the centered Gaussian density of positive definite covariance $V$. Fix a time $t\ge0$, a residue $s$, and a covariance $V\succeq D(t)$. Set

~~~math
     \delta=\beta^{-3/8},\qquad K=\beta^{1/4},\qquad u=u_s(t).
~~~

Let $x$ be uniform on $[0,1]$ and round $t+\delta x$ up to $j/m$ with $j\equiv s\bmod m$, at cost at most one in time. For either sign take

~~~math
      Y=\sigma\int_t^{j/m}u_s(a)\,da
        =-\sigma A^{-1}(u_s(j/m)-u_s(t)).
~~~

The inverse exists because the real parts of the eigenvalues are positive. We claim there is a deterministic $`W\succeq\delta^2 uu^*`$, independent of the sign, with

~~~math
  \boxed{\displaystyle
       \mathbb E_x\varphi_V(z-Y)\le C_0\varphi_{V+W}(z),\qquad
       \mathop{\mathrm{tr}}W\le 2\delta^2+C_0.}                         \tag{4}
~~~

The constant is absolute, independent even of the dimension. In particular if $`\|V^{-1/2}u\|\ge K`$ then

~~~math
   \ln\det(V+W)-\ln\det V
       \ge\ln(1+\delta^2 K^2)\ge\tfrac14\ln(1/\beta).                \tag{5}
~~~

To prove (4) write $d=Y-\sigma\delta xu$. For $j'\ge1$ put

~~~math
     a_{j'}=\frac{(\delta+1)^{j'+1}}{(j'+1)!}A^{j'}u,\qquad
     E=2uu^*+\sum_{j'\ge1}2^{j'+1}a_{j'}a_{j'}^* .
~~~

In the exponential series for the integral, the coefficient of $u$ left from rounding has absolute value at most one. All the coefficients on the displayed vectors $a_{j'}$ also have absolute value at most one. Weighted Cauchy–Schwarz with weights $2^{-j'-1}$ starting at zero gives $`dd^*\preceq E`$. Both $`\mathop{\mathrm{tr}} E`$ and $`\mathop{\mathrm{tr}}(V^{-1}E)`$ are bounded by an absolute constant. Indeed $A$ commutes with $e^{-tA}$ and $`\|V^{-1/2}e^{-tA}\|\le1`$. Thus the ordinary and whitened norms of $A^{j'}u$ are at most $`\sqrt2\,\beta^{j'}`$. The part of either trace from positive indices is $O(\beta^2(\delta+1)^4)$ since $\beta(\delta+1)=o(1)$.

For every $z$ we have

~~~math
  \varphi_V(z-d)\le
      e^{1/2}\left(\frac{\det(V+E)}{\det V}\right)^{1/2}
                       \varphi_{V+E}(z).
~~~

In fact $`z^*(V+E)^{-1}z\le(z-d)^*V^{-1}(z-d)+1`$ by using $`V+E\succeq V+dd^*`$ and the splitting $z=(z-d)+d$. The log determinant ratio is bounded by $`\mathop{\mathrm{tr}}(V^{-1}E)`$. Apply this comparison at $z-\sigma\delta xu$, then integrate over $x$. The uniform density on $[0,1]$ is bounded by an absolute constant times the standard normal density. Gaussian convolution gives (4) with $`W=E+\delta^2uu^*`$. The determinant lemma gives (5).

## Moving the covariance

Fix $T=n/m-2\delta>0$. Start with an independent centered Gaussian of covariance $D(T)$. Move $t$ backwards from $T$ to zero, maintaining a comparison covariance

~~~math
                V=D(t)+\sum_{\text{previous choices}} W .
~~~

At the start, and thereafter whenever some $`\|V^{-1/2}u_s(t)\|\ge K`$, use such a residue in (4), take a fresh independent uniform variable, add $Y$ to the random sum, and add $W$ to $V$. Repeat at the same time as long as the inequality holds. Otherwise move backwards until the first equality or the end. The maximum over the finitely many residues is continuous between choices. One may break all ties deterministically. In particular the schedule, covariances and number of variables do not depend on the sampled exponents or signs. Every exponent satisfies $0\le j<n$ because $\delta>1$.

For any prefix with $l$ choices, (5), the monotone increase of $D(t)$ in this direction and the trace bound in (4) give

~~~math
    \tfrac l4\ln(1/\beta)\le \ln\det V+2\mu T
                  \le 2\mu T+r\ln(1+C_1 l\delta^2/r).
~~~

Use $1+C_1 l\delta^2/r\le (1+C_1\delta^2)e^{l/r}$. Thus the process terminates and

~~~math
               l\ll \frac{\mu T}{\ln(1/\beta)}+r.                    \tag{6}
~~~

Compare the density of the sum including the initial Gaussian to a constant times $\varphi_V$. Each choice multiplies the constant by at most $C_0$ by (4). Between choices increasing $V$ to $V'$ costs at most $(\det V'/\det V)^{1/2}$ pointwise. By (3) the log determinant increase per unit of backward time on these intervals is

~~~math
            \mathop{\mathrm{tr}}(V^{-1}(-D'(t)))
                      =\mu\,\mathbb E_s\|V^{-1/2}u_s(t)\|^2
                      \le\mu K^2 .
~~~

At the end $V\succeq I$. If an atom of the sum without the initial Gaussian has mass $a$, the density at its center is at least $a\varphi_{D(T)}(0)$. Consequently

~~~math
       a\,e^{\mu T}\le C_0^l e^{\mu T K^2/2},\qquad
       -\ln a\ge nh-O\left(\frac{nh}{\ln(1/\beta)}+r+\mu\delta\right).
~~~

Equality of two signed readings implies equality of their sums of $Y$ by the common operator $-A^{-1}$ and the deterministic translations. Each original atom is therefore at most the largest atom just bounded. Together with (6) this proves (1) as $n$ grows at the fixed unit and grid.

## The pressure bound

Write $L=\ln(1/\beta)$ and $b=1/L$. If $P_\alpha(h)\le bh$ there is nothing to prove at $h$. Otherwise the [walk bound (4) and translation argument](the-critical-pressure-and-the-decay-of-a-character.md#a-finite-inequality) at $t=h$ apply with this $b$. Indeed a long fixed interval at the unit has a site of mean cosine exceeding $b$ by convexity, and all $n$ translates retain that bound on enlarging the interval by $n$ sites. Thus the walk of (1) with independent fair signs has negative log peak at most

~~~math
                n(h-P_\alpha(h))+o_n(n)+l\ln(1/b).
~~~

Averaging (1) over signs preserves its point probability bound. Divide by $n$ and let $n\to\infty$ at the fixed unit. This gives $P_\alpha(h)\ll h\ln(L)/L$. Monotonicity and the Lipschitz constant one prove (2).

For the signed return series $Z_n$ giving weight $z$ per occupied position, $1+t\cos y\le e^{t\cos y}$ for $0\le t\le1$ and supermultiplicativity yield $\ln Z_n(t/2)\le nP_\alpha(t)$. The [biased binary lower bound (6)](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) gives

~~~math
           \ln Z_n(t/2)\ge n(\ln(1+t)-H)-d\ln(6n)
~~~

with $d$ the degree. This proves the asserted limit for the pressure when $h\sim H$ and gives the same normalized limit for the signed series when $d\ln(6n)=o(nH)$. The upper bound applies at every width.

The argument allows arbitrary angular distributions within cells. For an unrestricted list the existence of one such grid carrying almost all the log mass has not been established.
