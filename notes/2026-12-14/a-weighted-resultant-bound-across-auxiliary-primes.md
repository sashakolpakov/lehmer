# A weighted resultant bound across auxiliary primes

Moderate divisibility at many primes can certify a positive fraction of independent binary positions. The finite test uses a sum of squares of valuations. The result below gives the fraction from that sum and specifies the size of the sum still needed to cover all inputs.

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$. Write $P_m$ for the monic polynomial on the $`m`$th powers of its $d$ conjugates, counted with multiplicity. Set

```math
 H=\ln M(P),\qquad F=\ln d-\frac1d\ln|\mathop{\mathrm{disc}}P|,
 \qquad F_+=\max(0,F),\qquad c_0=1-\ln2 .
```

Throughout a test we require $\mathbb Q(\alpha^m)=\mathbb Q(\alpha)$ for the powers used. A measure-preserving choice of $P$ satisfying this requirement at every power is given below.

## A finite test

Take any nonempty set $S$ of primes in $[Y,2Y]$, where $Y\ge2$. Put $t=|S|$ and calculate

```math
 T_p=\frac{v_p(\mathop{\mathrm{Res}}(P,P_p))}{d},\qquad
 g^2=\sum_{p\in S}(T_p\ln p)^2,\qquad
 v=F_++\ln(t+1)+c_0 .
```

Here $v_p(p)=1$. Then

```math
 H\ \ge\ \frac{v\,(g^2-v^2)_+}
                   {2(g+v\sqrt t)(g+2Yv\sqrt t)} .                 \tag{1}
```

All terms come from integer polynomials. Every prime in the interval can be included, even when the reduction has repeated roots. Indeed $P_p\equiv P\pmod p$ by Frobenius on the coefficients. Evaluating at a root of $P$ shows $`p^d\mid\mathop{\mathrm{Res}}(P,P_p)`$ by taking the field norm. Thus $T_p\ge1$. At squarefree primes $T_p$ also equals the average depth of the principal units above their residue representatives. [Single-prime depth formula](../2026-12-13/deep-frobenius-congruences-from-repeated-residue-roots.md#counting-the-actual-local-depths)

## Energy between powers of the conjugates

Let $E$ be a finite nonempty set of distinct positive exponents satisfying the field-degree condition. For $m\ne n$ set $`U_{mn}=d^{-1}\ln|\mathop{\mathrm{Res}}(P_m,P_n)|`$ and set $U_{mm}=0$. Choose any nonzero vector of nonnegative real weights $(w_m)_{m\in E}$ and put

```math
 W=\sum_{m\in E}w_m,\qquad V=\sum_{m\in E}w_m^2,\qquad
 A=\sum_{m\in E}m w_m .
```

The following weighted estimate holds.

```math
             w^\top U w
       \le V\bigl(F+\ln(W^2/V)+c_0\bigr)+2WAH .                 \tag{2}
```

Each $P_m$ is separable by the degree hypothesis. Roots in different layers have distinct absolute logarithmic heights $mH/d$, so all resultants in (2) are nonzero integers. In particular all off-diagonal entries are nonnegative. Any of them may be replaced on the left by a sum of its known prime valuations times $\ln p/d$. Different entries may use different primes.

For the proof, give each complex root $a$ of $P_m$ the weight $u_a=w_m$. Put $R_a=\max(1,|a|)$ and $z_a=a/R_a^2$. For all distinct roots,

```math
 |a-b|\le R_a R_b |1-z_a\overline{z_b}| .
```

When both roots are in the unit disk this follows from $|1-a\bar b|^2-|a-b|^2=(1-|a|^2)(1-|b|^2)\ge0$. Inverting both roots through the unit circle proves the case of two exterior roots. For one interior and one exterior root the displayed inequality is an equality.

Set $x=V/(dW^2)$ and $\sigma=1-2x$. The inequality $0<x\le1/2$ follows from $d\ge2$ and $V\le W^2$. For $|u|\le1$ the maximum modulus principle applied to $(1-u)/(1-\sigma u)$ gives

```math
 |1-u|\le \frac{2}{1+\sigma}|1-\sigma u| .
```

On the boundary the quotient attains its maximum at $u=-1$, as seen by squaring its modulus. The absolutely convergent logarithm series on the disk gives

```math
 \sum_{a,b}u_a u_b\ln |1-\sigma z_a\overline{z_b}|
   =-\sum_{k\ge1}\frac{\sigma^k}{k}
        \left|\sum_a u_a z_a^k\right|^2\le0 .
```

Each diagonal term has logarithm $\ln(1-\sigma|z_a|^2)\ge\ln(1-\sigma)$. Deleting the diagonal therefore gives an upper bound $dV\ln(1/(2x))$ for the remaining regularized sum. Replacing its kernel by $\ln|1-z_a\overline{z_b}|$ costs at most $(dW)^2(1-x)\ln(1/(1-x))\le dV$, since $(1-x)\ln(1/(1-x))\le x$. The factors $R_a R_b$ add at most $2dWAH$ since $\sum_a u_a\ln R_a=AH$. Consequently

```math
 \sum_{a\ne b}u_a u_b\ln|a-b|
   \le dV\bigl(\ln(dW^2/V)+c_0\bigr)+2dWAH .
```

The sum on the left equals $`d w^\top U w+\sum_m w_m^2\ln|\mathop{\mathrm{disc}}P_m|`$. The order $\mathbb Z[\alpha^m]$ has finite index in $\mathbb Z[\alpha]$, so each absolute discriminant is at least $`|\mathop{\mathrm{disc}}P|`$. Division by $d$ and subtraction of the within-layer terms prove (2). In spectral form it gives $\rho(U)\le F+\ln|E|+c_0+2|E|(\max E)H$ by choosing a nonnegative eigenvector for the largest eigenvalue and applying $W^2\le|E|V$.

## The star on one power and many primes

Apply (2) to $`E=\{1\}\cup S`$, keeping only the entries between $1$ and $p$ and only the valuation at that same $p$. Their lower bounds are $b_p=T_p\ln p$. For any $a>0$ use $w_1=1$ and $w_p=a b_p/g$. The retained quadratic form is $2ag$. By Cauchy–Schwarz, $V=1+a^2$, $W\le1+a\sqrt t$, $A\le1+2Ya\sqrt t$, and $W^2/V\le t+1$. This proves

```math
 2ag\le (1+a^2)v+2(1+a\sqrt t)(1+2Ya\sqrt t)H .
```

Substitute $a=v/g$ to obtain (1), using $H\ge0$ if $g\le v$. The occurrence of $g$ is also the eigenvalue computation for the star matrix with edge weights $b_p$. Its largest eigenvalue is $\sqrt{\sum_p b_p^2}$.

## A scale at which the bound is uniform

Consider any sequence of these polynomials with $F\to\infty$. Fix $B,c>0$. For each polynomial take **all** primes in

```math
   Y\le p\le 2Y,\qquad Y=B\sqrt{F\ln F},
   \qquad R=\left(\frac1t\sum_{Y\le p\le2Y} T_p^2\right)^{1/2}.
```

If $\liminf R/(F/\ln F)^{3/4}\ge c$, then

```math
                 \liminf H\ge\frac{(c^2 B/2-1)_+}{8 B^2} .       \tag{3}
```

In particular, if this RMS hypothesis holds on the interval with $B=4/c^2$, then $\liminf H\ge c^4/128$. On the interval with $B=1$, a coefficient $c=3$ gives $\liminf H\ge 7/16$.

Indeed $t\sim Y/\ln Y$, so $v/F\to1$, $Yt/F\to2B^2$, and $g\ge R\sqrt t\ln Y$ gives $\liminf g/v\ge c\sqrt{B/2}$. [Prime number theorem, NIST DLMF](https://dlmf.nist.gov/27.2#i)

For each fixed $1<r<c\sqrt{B/2}$ one has $g/v\ge r$ eventually. For $z\ge1$ the function $(z^2-1)/((z+\sqrt t)(z+2Y\sqrt t))$ increases, since it is the product of the increasing nonnegative factors $(z-1)/(z+\sqrt t)$ and $(z+1)/(z+2Y\sqrt t)$. Hence (1) at $z=r$ gives $\liminf H\ge(r^2-1)/(8B^2)$. Taking $r$ up to $c\sqrt{B/2}$ proves (3), also using $H\ge0$ when the expression in parentheses is nonpositive.

Any bound $H\ge h>0$ from (1) guarantees $2a/(5\lceil\ln(3)/h\rceil)$ original positions with distinct binary sums at short-list width $a$ under the marked-factor transfer hypotheses. For instance the $B=1,c=3$ condition gives $H>2/5$ eventually, hence at least $2a/15$ positions. For a marked unit with unstable power degrees, group its conjugates by root-of-unity ratios and replace it by the product of the conjugates in one class. This preserves $H$ and makes all powers degree-stable. Use the degree and discriminant of that product's minimal polynomial to compute $F$. [All-width extraction](../2026-12-13/a-joint-modulo-two-and-three-certificate-for-the-third-growth-threshold.md#a-positive-fraction-of-the-original-powers) · [Measure-preserving class products](../2026-12-13/a-degree-cutoff-from-the-confluent-vandermonde-determinant.md#the-arithmetic-lower-bound)

The open coverage question is whether the required inputs always have sufficient aggregate divisibility in this range or another source of a uniform bound. The unconditional estimate $T_p\ge1$ alone falls below the scale in (3) as $F$ grows.
