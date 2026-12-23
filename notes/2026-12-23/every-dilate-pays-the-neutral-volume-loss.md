# Every dilate pays the neutral volume loss

The [finite projection argument](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md) also gives a lower bound for the **minimum over all nonzero dilates** of a binary row. The multiplier need have no relation to the powers in that row. We can retain both lattice indices, even when the multiplier contracts the projection in most directions.

## Ordinary sums at the full bit length

Let $p$ be an $m$-bit prime and $z$ have order at least $m$. Set

~~~math
 B=\sum_{j=0}^{m-1}\{0,z^j\},\qquad
 s=\frac{\ln|B|}{m},\qquad
 g(y)=\ln\frac{|B+yB|}{|B|},\qquad
 t=\min_{y\in\mathbb F_p^\times}g(y).
~~~

Assume $m$ sufficiently large and

~~~math
      s\le10^{-5},\qquad t\le c(\ln m/\ln\ln m)^2
~~~

with an absolute sufficiently small $c>0$. There is a common nontorsion unit $\theta$ reducing to $z$ with
$d=[\mathbb Q(\theta):\mathbb Q]\ll t$ and $H=\ln M(\theta)\le s$. Write

~~~math
   L=\mathbb Z[\theta],\qquad r=\#\{\tau:|\tau\theta|\ne1\},
   \qquad X=\frac{d\ln(2d)+d^2H}{\ln m},\qquad
   a=\min\left(d,r+\frac{d\ln(2d)}{\ln m}+\sqrt{rX}\right).
~~~

There are absolute constants such that

~~~math
 \boxed{\displaystyle
       t\ge d\ln2+\frac{3}{2\pi}d s^2-C a\ln(ed/a).}                 \tag{1}
~~~

More precisely, every $y$ with $g(y)\le m^{1/5}$ has a collision and lifts through that collision to a unique ratio $\beta$ in $\mathbb Q(\theta)^\times$. Set $`M_+=[L+\beta L:L]`$, $`M_-=[L+\beta^{-1}L:L]`$. Then

~~~math
 \boxed{\displaystyle
      g(y)\ge \tfrac12\ln(M_+M_-)+d\ln2+\frac{3}{2\pi}d s^2
                            -C a\ln(ed/a).}                           \tag{2}
~~~

In particular, if $r$ stays bounded and $d\to\infty$, then

~~~math
             \min_{y\ne0}\frac{|B+yB|}{2^d|B|}
                   \ \ge\ \exp\left((3/(2\pi)-o(1))d s^2\right).      \tag{3}
~~~

This includes Salem lifts. The gain tends to infinity even if $s$ tends to zero. Indeed $d\ll(\ln m)^2$ implies $a/d\ll (\ln(2d))/\sqrt d+d^{-1/4}$ for bounded $r$, and the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $s\ge H\gg(\ln\ln d/\ln d)^3$ for large $d$. Thus $a\ln(ed/a)=o(d s^2)$.

## The same test on a row of larger stride

There is a second setting for (1)–(3). Let $Q\ge2$, take a $2Qm$-bit prime, let $x$ have order greater than $\sqrt p$ and use $z=x^Q$ in the definition of $B$. Replace the two smallness assumptions by

~~~math
                 1/200\le s\le1/100,\qquad
                 g(x)\le c(\ln m/\ln\ln m)^2 .
~~~

Now $\theta=\alpha^Q$ where $\alpha$ reduces to $x$ and $\mathbb Q(\alpha)=\mathbb Q(\theta)$. For instance, if $g(x)=O(\ln m)$ and $r=o(d)$ then $a=o(d)$, so **every** nonzero $y$ satisfies

~~~math
           \frac{|B+yB|}{2^d|B|}\ge
                     \exp\left((3/(80000\pi)-o(1))d\right).           \tag{4}
~~~

In both settings the gain is measured in the degree. It can stay bounded as $m$ grows with the field fixed. This leaves open [divergence at one fixed stride](counting-zeros-of-a-polynomial-of-two-row-ratios.md#what-happens-at-an-individual-stride).

## The common lift

Write $S=ms$ and $\kappa=g(1)$. Since $-B$ is a translate of $B$, Ruzsa's triangle inequality gives $\kappa\le2t$. In the first setting the [ordinary doubling lift](../2026-12-15/how-far-one-ordinary-binary-doubling-lifts-the-digit-alphabet.md) at $\eta=1/2$ has $w\gg m/\kappa\gg\ln m$, so all binary equalities lift, with $d\ll\kappa$. The [degree and measure argument](expansion-of-ordinary-binary-sums-against-an-arbitrary-addend.md#the-degree-and-the-range) gives nontorsion and $H\le s$. In the second setting use the [one-collision lift (4)](two-adjacent-binary-rows-at-arbitrary-stride.md#when-a-collision-forces-a-common-number-field) as in the [finite inequality](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md#a-finite-inequality), which gives $d\le5\kappa$ and the same facts. In either case we can take $c$ small enough that

~~~math
        d\le10^{-6}(\ln m/\ln\ln m)^2,\qquad
        1/d\ll H\le s\le1/100,\qquad
        D=d\ln(8m),\qquad D/S\ll d^2\ln(8m)/m .
~~~

The lower bound on $H$ follows from the degree estimate and finiteness for bounded $d$.

Fix $y\ne0$ with $`g(y)\le m^{1/5}<S`$. Two distinct pairs give the same sum. Hence $y$ is the quotient of two nonzero signed differences of binary readings. Write $\beta$ for the corresponding quotient at $\theta$ and $A$ for the binary row at $\theta$. The [cross multiplication argument](a-uniform-lower-bound-for-every-dilate-of-ordinary-binary-sums.md#choosing-the-length-and-returning-to-the-prime) applies since $`d\ln(2m^2)+2mH<\ln p`$. Thus $\beta$ is independent of the collision, and

~~~math
              g(y)=\ln\frac{|A+\beta A|}{|A|}
                   =\ln\frac{|A+\beta^{-1} A|}{|A|}.
~~~

## Bounding the cost of large dilations

Factor $\beta O=\mathfrak a\mathfrak b^{-1}$ into relatively prime integral ideals of the maximal order $O$. Put

~~~math
  v_\tau=\ln|\tau\beta|,\quad U=\sum_\tau |v_\tau|,\quad
  h=\ln N\mathfrak b+\sum_\tau\max(0,v_\tau),\qquad
  P=\ln N\mathfrak b+\sum_\tau\ln(1+e^{v_\tau}).
~~~

By the [Gaussian estimate](averaging-gaussian-scales-for-the-growth-of-every-dilate.md#the-number-field-estimate) and its choice of parameters, $g(y)\ge(1-O(D/S))\min(S,P)$. This step uses the number field inequality on $A$ with $mH\le S$, so also holds in the second setting. Thus $h\le P\le 2m^{1/5}$ and $g(y)\ge P-o(1)$ uniformly.

The index $[O+\beta O:O]$ is $N\mathfrak b$ by coprimality. Hence $`M_+\le[O:L]N\mathfrak b`$ and similarly $`M_-\le[O:L]N\mathfrak a`$. The Vandermonde bound gives $\ln[O:L]\le(d/2)\ln d+(d-1)H$ and the norm formula gives

~~~math
   P=\tfrac12\ln(N\mathfrak a\,N\mathfrak b)
                    +d\ln2+\sum_\tau\ln\cosh(v_\tau/2).
~~~

In particular $`\ln M_\pm\le m^{1/4}`$ for large $m$, since $\ln N\mathfrak a\le h$. When $U>10d\ln(2d)$, use $`\ln\cosh(v/2)\ge |v|/2-\ln2`$ to get (2) directly, with room to spare.

## Averaging the two orientations

It remains to handle $U\le10d\ln(2d)$. For either $\gamma=\beta$ or $\gamma=\beta^{-1}$ use the [coverage of additive quotients](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md#uniform-coverage-of-additive-quotients) on $J=L\cap\gamma^{-1}L$. Its index is $`M_\pm`$, with the sign matching the orientation. The first $\lfloor m^{3/4}\rfloor$ bits suffice to attain every residue. This already gives $`g(y)\ge\max(\ln M_+,\ln M_-)`$ by counting disjoint translates modulo $L$. Thus we may assume $a/d$ is smaller than a sufficiently small absolute constant, since otherwise (2) follows by increasing $C$.

Retain the neutral coordinates from the [finite projection proof](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md#how-many-ratios-need-to-be-removed), further discarding all coordinates with $`|v_\tau|>(\ln m)/8`$. This costs at most $8U/\ln m=O(a)$ additional coordinates. Conjugate pairs stay together. Denote the remaining number by $b$, so $b\ge d/2$, $b\ge4$ and $d-b=O(a)$. The [volume lower bound (7)](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md#the-volume-of-the-finite-projection) continues to hold for the resulting normalized zonotope $`Z_m`$, since deleting coordinates preserves the separation within each color, the multiplicity bounds and the upper bound on the number of marked pairs.

For the first row use the [body in (8)](a-uniform-neutral-gain-on-two-adjacent-binary-rows.md#a-finite-net-and-the-entropy-bound) at this $b$ and the actual rate $s$. In the full-length setting $s$ may decrease. The parameter $`\lambda=\pi^2 a_b/(3s)`$ stays bounded below, which suffices for the same directional net estimate. The Lipschitz bound is independent of $\lambda$ after division by $\lambda$. Since $\ln(2\cosh t)\ge\ln2$, the body $K$ contains a ball of radius $\gg s\gg1/d$. We still have

~~~math
  \mathop{\mathrm{vrad}}(K)\le
     \frac{1-3s^2/\pi+O(1/b)}{\sqrt{2\pi}}+m^{-1/4},\qquad
  \mathop{\mathrm{vrad}}(Z_m)\ge
     \frac1{\sqrt{2\pi}}\exp\big(-O((a/b)\ln(ed/a))\big).
~~~

Within each residue of the second input, rounding the remaining bits and correcting with the reserved bits gives mesh $`O(\sqrt b\,m^{-1/4})`$ before multiplication. On these planes both multipliers have norm at most $m^{1/8}$. Consequently the mesh in units of $K$ after multiplication is $`O(d\sqrt b\,m^{-1/8})`$, which costs $o(1)$ in the log estimate after smoothing at its square root. The real determinant in absolute value on these planes is $\exp(\pm b w)$, where $`w=b^{-1}\sum_{\tau\ \mathrm{retained}}v_\tau`$.

Apply the [projected net inequality (4)](../2026-12-21/the-neutral-gain-in-an-overlap-of-two-ordinary-binary-sums.md#growth-from-a-projected-net) separately in every second-input residue, and sum over the disjoint output cosets. With $`\lambda_0=\mathop{\mathrm{vrad}}(Z_m)/\mathop{\mathrm{vrad}}(K)`$ this gives both bounds

~~~math
              g(y)\ge\ln M_\pm+
                      b\ln(1+\lambda_0 e^{\pm w})-o(1).
~~~

Average them. In fact we can retain a term for the distortion. Write $`l=\ln\lambda_0`$. The identity $\ln(1+e^v)=\ln2+v/2+\ln\cosh(v/2)$ and convexity and evenness of $\ln\cosh$ give

~~~math
 \tfrac12\sum_{\pm}\ln(1+\lambda_0 e^{\pm w})
              \ge \ln2+l/2+\ln\cosh(w/2).
~~~

By the displayed radii and $-\ln(1-t)\ge t$ for $`t<1`$, we have $b l\ge(3/\pi)b s^2-O(a\ln(ed/a))$. Paying $O(a)$ to replace $b$ by $d$ in the main terms proves (2), with an additional $b\ln\cosh(w/2)$ in this case. The minimizing $y$ satisfies its size cap, giving (1).
