# Torsion rotations of powers of consecutive residues

For an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$. Write $`K_p(x)`$ for the reciprocal probability that two independent fair binary words give the same subset sum of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. The number of distinct sums is at least $`K_p(x)`$.

Fix any cap $`U(p)=p^{o(1)}`$. On a set of primes of relative density one, choose any $`z`$ with $`z(z+1)(z^2+z+1)\ne0`$, any $`a,b\in\mathbb F_p^\times`$ of orders at most $`U(p)`$, and any integers $`2\le r,s\le U(p)`$. Then, uniformly,

~~~math
 K_p(a z^r)K_p\big(b(1+z)^s\big)\ge p^{1-o(1)}.
~~~

If $`x=a z^r=b(1+z)^s`$, then $`K_p(x)\ge p^{1-o(1)}`$. An arbitrary translate $`y+\xi`$ with $`\xi`$ of subpower order is covered by taking $`z=y/\xi`$ and absorbing $`\xi^r,\xi^s`$ into the two rotations. The new orders are still subpower. At a primitive cube root $`z`$, taking $`a=b=1`$ makes both original powers have order at most six, so these exceptions are necessary. [The unrotated theorem](binary-subset-sums-at-powers-of-consecutive-residues.md)

## Two units in an intersection of annuli

Suppose $`z`$ and $`z+1`$ are algebraic units and, at every conjugate, their squared moduli $`R=|z|^2`$ and $`S=|z+1|^2`$ are both in $`[1/2,2]`$. Put $`w=z(z+1)`$, $`v=w+w^{-1}`$. Then $`w=-1`$ or $`w^2+w+1=0`$.

To prove this, the algebraic integer $`P(v)=v(v+1)(v+2)^2`$ has $`|P(v)|<1`$ on the entire closed region in the complex $`z`$-plane. Indeed $`w`$ never vanishes there. By the maximum modulus principle and the symmetry $`z\mapsto-1-z`$, it suffices to check the arcs $`R=1/2`$ and $`R=2`$ for $`1/2\le S\le2`$. Set

~~~math
 L=RS,\qquad D=(R-S)^2-R-S,\qquad
 N_c=(L-1)^2+D^2+cD(L+1)+c^2 L.
~~~

Here $`L=|w|^2`$, $`D=2\Re w`$, and $`N_c/L=|v+c|^2`$. Thus the inequality on either arc is $`f(S)=L^4-N_0N_1N_2^2>0`$. This degree-sixteen polynomial has strictly positive Bernstein coefficients on $`[1/2,2]`$. Their exact minima are $`31/65536`$ at $`R=1/2`$ and $`43927/65536`$ at $`R=2`$. The following rational calculation verifies both rows. The Bernstein basis is nonnegative and sums to one throughout the interval.

```python
from math import comb
from sympy import Poly, QQ, Rational, symbols

S = symbols("S")
half = Rational(1, 2)
for R, numerator in [(half, 31), (2, 43927)]:
    L = R*S
    D = (R-S)**2-R-S
    def N(c):
        return (L-1)**2+D**2+c*D*(L+1)+c*c*L

    f = Poly(L**4-N(0)*N(1)*N(2)**2, S, domain=QQ)
    assert f.degree() == 16
    g = f.shift(half)  # coefficients about the left endpoint
    bernstein = [
        sum(g.nth(j)*(3*half)**j*Rational(comb(i,j), comb(16,j))
            for j in range(i+1))
        for i in range(17)
    ]
    assert min(bernstein) == Rational(numerator, 65536)
```

The integral norm now forces $`P(v)=0`$. If $`v=-2`$ then $`w=-1`$, and if $`v=-1`$ then $`w^2+w+1=0`$. The remaining value $`v=0`$ gives $`w=\pm i`$. In that case $`RS=1`$, and $`D=0`$ gives $`(R+S)^2-(R+S)-4=0`$. Its positive root exceeds $`5/2`$, whereas $`R+R^{-1}\le5/2`$ on the interval. This proves the classification.

In particular consider two trimmed differences of unequal binary words, with coefficients in $`\{-1,0,1\}`$ and both end coefficients nonzero. Suppose their respective roots include $`a z^r`$ and $`b(1+z)^s`$ for complex roots of unity $`a,b`$ and integers $`r,s\ge2`$. All roots of a trimmed difference are units of modulus strictly between $`1/2`$ and $`2`$, by the geometric bound on the leading coefficient and the same bound on the reversed polynomial. Hence $`z,z+1`$ satisfy the classification. Apart from $`C(z)=z^2+z+1=0`$, the only possibility is

~~~math
 Q(z)=(z(z+1))^2+z(z+1)+1=z^4+2z^3+2z^2+z+1=0.
~~~

## Removing the ordinary and quartic factors separately

Work on a prime dyad $`X<p<2X`$, with $`X`$ a power of two, and use the maximum of the prescribed caps on the dyad, enlarged to at least two. Denote it by $`T=X^{o(1)}`$. The possible complex ordered pairs $`(a,b)`$ of roots of unity of orders at most $`T`$ number $`O(T^4)`$, and each field $`E=\mathbb Q(a,b)`$ has degree at most $`T^2`$. Every pair of the indicated finite-field rotations lifts at a place above $`p`$, by reducing the corresponding roots of unity. All the exponents together give at most $`T^2`$ choices.

Take trimmed differences $`A,B`$ of two independent pairs of unequal words. In $`E[Z]`$ normalize $`A(aZ^r)`$ to be monic and divide out all irreducible factors it shares with $`C Q`$, to their full multiplicity. The resulting monic polynomial $`A_0`$ has integral coefficients over the ring of integers of $`E`$, since its roots are algebraic integers. The classification gives a nonzero resultant $`\mathop{\mathrm{Res}}(A_0,B(b(1+Z)^s))`$. At a modular common zero off $`C Q`$ the prime divides the rational norm of this resultant. Indeed the removed factors divide a power of $`C Q`$, also over the ring of integers by monicity.

At each embedding of $`E`$, the degree of $`A_0`$ is at most $`rn`$ and its Mahler measure is at most $`n`$. The normalized original polynomial has this bound since $`|a|=1`$ and composition with $`Z^r`$ preserves its measure. Each deleted monic factor has measure at least one. The second polynomial has coefficient one-norm at most $`n2^{sn}`$. Evaluation at the roots bounds the log absolute rational norm by $`O([E:\mathbb Q]rs n^2)`$. After summing over all complex labels this is $`X^{o(1)}`$ for each fixed pair of word differences, including the case where the same difference is used twice.

It remains to count the quartic residues. The polynomial $`Q`$ is irreducible. Over $`\mathbb Q(w)`$, with $`w`$ a primitive cube root, the discriminant of $`Z^2+Z-w`$ is $`1+4w`$, of rational norm $`13`$, so it is not a square. The involution $`z\mapsto-1-z`$ exchanges $`R,S`$. Moreover $`RS=1`$ and $`D=-1`$, hence $`R+S=(1+\sqrt{13})/2>17/10+10/17`$. Consequently $`\max(R,S)>17/10`$ and the other squared modulus is below one. Each of $`a z^r`$ and $`b(1+z)^s`$ separately has a conjugate $`\alpha`$ of modulus $`h>17/10`$. For $`h\ge2`$ all positions are dissociated by leading-term domination for a finite word. For $`17/10<h<2`$, the four digits $`0,1,\alpha,1+\alpha`$ have minimum separation at least $`h-1`$ and diameter at most $`h+1`$. Since $`h^2(h-1)>2`$, we have $`(h-1)(h^3-1)>h+1`$. In radix $`\alpha^3`$ the highest differing block thus dominates the geometric sum of all lower block differences. All binary sums on the two positions $`0,1`$ modulo three are distinct. Conditioning on the remaining bits of one word and the entire other word bounds each native collision probability by $`2^{-2\lfloor n/3\rfloor}`$. Independence bounds the joint probability by $`2^{-4\lfloor n/3\rfloor}`$.

For the reduction step take the at most four complex quartic roots with each torsion label and exponent pair. Every residue root of $`Q`$ lifts simultaneously with the rotations by fixing a place of the splitting field above $`p`$ and reducing complete factorizations. The individual value fields needed for norms have degree at most $`4T^2`$. At every embedding $`|z|,|1+z|\le2`$ for these roots, as follows from the expressions for $`RS`$ and $`R+S`$. Any nonzero value $`A(a z^r)`$ therefore has log absolute rational norm at most $`4T^2(\log n+nr\log2)`$, with the corresponding bound for $`B`$. For a fixed pair of unequal words in each slot, a modular joint collision at a quartic label which fails in characteristic zero forces $`p`$ to divide at least one of these nonzero norms. Summing over labels again costs $`X^{o(1)}`$. The native joint events themselves have union probability at most $`X^{o(1)}2^{-4\lfloor n/3\rfloor}`$ over all labels. Applying the individual word norm bound and the same prime average separately to each slot also gives $`K_p\ge p^{2/3-o(1)}`$ for **each** powered input at the quartic residues, uniformly over the rotations. For an exponent at least three the conjugate modulus exceeds $`(17/10)^{3/2}>2`$, so every position is dissociated and the individual estimate improves to $`K_p\ge p^{1-o(1)}`$.

Finally average over the two independent pairs of fair words. Identical words in either pair contribute at most $`2^{1-n}`$. For the non-native events just bounded, the expected sum of $`\log p`$ over primes admitting any witness is $`X^{o(1)}`$. Markov's inequality with a subpower margin makes their probability at most $`p^{-1+o(1)}`$ outside $`o(X/\log X)`$ primes of the dyad. This bounds the supremum over all permitted inputs and gives the claimed product estimate. Summing exceptional counts over dyads gives relative natural density zero.

For a shared value $`x`$ use just one random pair and set $`B=A`$. Off $`C Q`$ the same nonzero resultant controls the single off-diagonal word collision. At a native quartic root the identity $`a z^r=b(1+z)^s`$ is impossible, since an embedding makes $`|z|>1>|1+z|`$. Its nonzero difference has log absolute rational norm $`O(T^2(r+s+1))`$. Removing the prime divisors over all labels costs $`X^{o(1)}`$ and rules out any quartic shared value at the retained primes. Adding the single diagonal probability $`2^{-n}`$ finishes the proof.
