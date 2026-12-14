# One real number determines the next digit of a deep Salem witness

Let $\tau$ be a Salem number of degree $2n$, with $n\ge2$, and assume its minimal polynomial $P$ is irreducible modulo two. Write $R=\mathbb Z[\tau]$ and $\theta=\tau+\tau^{-1}$. Let $G$ be a signed polynomial with $t$ nonzero coefficients and suppose $v=G(\tau)/q$ is a nonzero member of $R$ for $q=2^k$. Assume $q>2t\sqrt{n-1}$. Form the single real number

```math
       u=\frac{G(\tau)G(\tau^{-1})}{q^2},\qquad
       L_j=\left\lceil(2+\tau^j+\tau^{-j})u\right\rceil
                                  \quad(j\in\mathbb Z).
```

Then $G(\tau)\in2qR$ if and only if the first $n$ integers $L_1,\ldots,L_n$ are even. For every integer $j$, including arbitrarily large positive or negative $j$, the rounding satisfies

```math
       0\lt L_j-(2+\tau^j+\tau^{-j})u
                  \le 4(n-1)(t/q)^2<1 .                                \tag{1}
```

When the next digit is nonzero, the parity sequence has exact period equal to the order of $\tau\bmod2R$. At full order $2^n+1$, the parities must exhibit every binary pattern of any positive length $s\le n/2-2$. This is a constraint on every choice of witness signs at arbitrarily large depth. The condition on $q$ uses the number of occupied sites, independent of their span.

## The trace and the parity test

Set $K=\mathbb Q(\tau)$ and $F=\mathbb Q(\theta)$. The nontrivial automorphism of $K/F$ sends $\tau$ to $\tau^{-1}$. Thus $u$ is the relative norm of $v$ and belongs to $S=\mathbb Z[\theta]$. Indeed $R=S+\tau S$ by the quadratic equation for $\tau$, and multiplying $a+\tau b$ by $a+\tau^{-1}b$ gives $a^2+\theta ab+b^2$.

At each of the $n-1$ other embeddings of $F$, the value of $u$ is $|G(z)|^2/q^2\in(0,(t/q)^2]$ for a unit-circle conjugate $z$ of $\tau$. The factor $2+z^j+z^{-j}$ belongs to $(0,4]$ since $z$ has infinite order. Consequently the trace to the rationals of $(2+\tau^j+\tau^{-j})u$ is an integer strictly above the distinguished real value and within the error in (1). This proves both (1) and the identification of the ceiling with the trace, including at negative $u$.

In fact $|v|$ is a Pisot generator of the entire field $K$. At every nondistinguished embedding its modulus is at most $t/q<1$, including at $\tau^{-1}$. The nonzero integral norm gives $|v|>1$. If $v$ belonged to a proper subfield its distinguished embedding would extend at least twice to $K$, contradicting the bound at every other embedding. The same reasoning applied in $F$ makes $|u|$ a totally real Pisot generator there. The notation for absolute values in these assertions means choosing the sign at the distinguished embedding.

Put $Q=2^n$, let $x$ be the image of $\tau$ in $R/2R=\mathbb F_{Q^2}$ and set $w=(v\bmod2)^{Q+1}$. The involution on this residue field is nontrivial, since it sends $x$ to $x^{-1}\ne x$, so $x^Q=x^{-1}$. The element $y=x+x^{-1}$ has degree $n$ because $x$ has degree $2n$ and satisfies a quadratic over $\mathbb F_2(y)$. In particular $S/2S=\mathbb F_Q$, and $w$ is the image of $u$. Reduction of the integral trace in the basis of $S$ gives

```math
      L_j\bmod2
        =\mathrm{Tr}_{\mathbb F_Q/\mathbb F_2}\big(w(x^j+x^{-j})\big)
        =\mathrm{Tr}_{\mathbb F_{Q^2}/\mathbb F_2}(w x^j).            \tag{2}
```

The first $n$ vectors $x^j+x^{-j}$ for $1\le j\le n$ form a basis of $\mathbb F_Q$ over $\mathbb F_2$. The trace polynomials $C_j(Y)$ giving these vectors are monic of degree $j$ and have zero constant term in characteristic two. Thus $C_1,\ldots,C_{n-1}$ span the polynomials of degree below $n$ with zero constant term. The minimal polynomial of $y$ has constant term one, so $C_n$ reduced modulo that polynomial has constant term one. The trace pairing is nondegenerate and $w=0$ is equivalent to $v\in2R$, proving the claimed test. If $w\ne0$ and the sequence has period $l$, (2) forces $w(x^l-1)$ to pair to zero against all powers of $x$. These powers span $\mathbb F_{Q^2}$, so $x^l=1$. The order of $x$ itself is a period.

## Frequencies of the ceiling parities at full residue order

Suppose $w\ne0$ and $x$ has order $Q+1$. For each prescribed binary word of length $1\le s\le2n$, its number of cyclic occurrences in one period differs from $(Q+1)/2^s$ by at most $2(1-2^{-s})\sqrt Q$. In particular all the stated shorter patterns occur.

To prove the count, let $`C`$ be the order-$`Q+1`$ subgroup and write $`\psi(t)=(-1)^{\mathrm{Tr}_{\mathbb F_Q/\mathbb F_2}(t)}`$. For $`c\ne0`$ in $`\mathbb F_{Q^2}`$ put $`a=c^{Q+1}`$. As $`z`$ runs through $`C`$, the products $`cz`$ have norm $`a`$. There is one such product of relative trace zero. For a nonzero trace $`t`$ there are two if $`\mathrm{Tr}_{\mathbb F_Q/\mathbb F_2}(a/t^2)=1`$, and zero otherwise, by the quadratic equation $`Y^2+tY+a=0`$. Hence the character sum of $`(-1)^{\mathrm{Tr}_{\mathbb F_{Q^2}/\mathbb F_2}(cz)}`$ on $`C`$ equals $`-\sum_{t\ne0}\psi(t+\sqrt a/t)`$. The latter sum in absolute value is at most $`2\sqrt Q`$. Indeed the elliptic curve $`Y^2+XY=X^3+\sqrt a X`$ has $`Q+1+\sum_{t\ne0}\psi(t+\sqrt a/t)`$ rational points. Count the fibers at $`X\ne0`$ using $`Y/X`$, then include $`(0,0)`$ and the point at infinity. The curve is nonsingular since $`\sqrt a\ne0`$. [Hasse's point-count bound](https://ocw.mit.edu/courses/18-783-elliptic-curves-spring-2021/5e4e3bd15c9a81db2ac186628da095bf_MIT18_783S21_notes7.pdf#page=1)

Expand the indicator of a prescribed pattern in the $2^s$ binary characters on its coordinates. Each nonconstant character contributes such a circle sum with $c=w\sum_{j<s}e_j x^j\ne0$, since $s\le2n$ and the $e_j$ are the bits of a nontrivial character. The trivial character supplies $(Q+1)/2^s$. This proves the frequency estimate.

At a proper residue order $h$, the same expansion gives an elementary bound with main term $h/2^s$ and error at most $(1-2^{-s})(Q^2(3h-2))^{1/4}$. Indeed the subgroup $C_h$ of order $h$ has at most two ordered representations of any nonzero sum $b=z+z'$ of its elements. Since $z^Q=1/z$ and $(z+b)^Q=1/(z+b)$, the element $z$ solves $z(z+b)=b/b^Q$. The zero sum has exactly $h$ representations. The sum of squared representation counts is therefore at most $3h^2-2h$. By character orthogonality the sum of fourth powers of the absolute character sums over all $c\in\mathbb F_{Q^2}$ is at most $Q^2(3h^2-2h)$. The sum for a nonzero $c$ is constant on $c C_h$, giving the asserted fourth-root bound. For example, at $h\ge Q^{2/3+\epsilon}$ every fixed pattern eventually occurs.

For example take the larger real root of $P=X^4-X^3-X^2-X+1$. Its trace polynomial is $Y^2-Y-3$ with one root above two and one in $(-2,2)$, and $P\bmod2=\Phi_5$ is irreducible. Set $G=X^{40}-1$ and $q=16$. The identity $(\tau^{10}-1)/4=8\tau^3+6\tau^2+2\tau-5$ gives $v\bmod2=1$ after two squarings, since $(a^2-1)/(2b)=(a-1)(a+1)/(2b)$ and an element $a\equiv1\bmod4$ has $(a+1)/2\equiv1\bmod2$. Thus $w=1$ and (2) gives the parity period $0,1,1,1,1$ starting at $j=0$.

For a witness of polynomial width in $n$ at depths $k\ge\epsilon n$ with fixed $\epsilon>0$, the error in (1) tends to zero exponentially, uniformly in $j$. To obtain a uniform growth estimate one still has to produce, within the required width, a nonzero witness whose first $n$ ceilings are all even. The frequency count describes a witness that fails that test over its full residue period, whose length can be exponential in $n$. [Quadratic width and the needed depth](../2026-12-13/the-first-extra-binary-equality-modulo-an-integer.md#bounds-at-every-modulus)
