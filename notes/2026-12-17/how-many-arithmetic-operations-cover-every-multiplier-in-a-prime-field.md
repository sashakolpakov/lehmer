# How many arithmetic operations cover every multiplier in a prime field?

For a prime $`p`$ put $`L=\ln p`$, $`W=\ln L`$, $`V=\ln W`$ and $`n=\lceil\log_2p\rceil`$. Let $`Y_n(x)`$ count the ordinary sums of subsets of $`1,x,\ldots,x^{n-1}`$ in the prime field. An eligible multiplier has multiplicative order at least $`n`$. For fixed $`b\ge2`$ let $`t_b(p,x)`$ be the fewest operations needed to produce $`x`$ starting from zero and one. The allowed operations are field addition, subtraction, multiplication, defined division, and choice of a root of any order from two through $`b`$. Values in the algebraic closure are allowed along the way.

There are absolute constants $`c>0,C>0`$ and a constant $`K_b`$ depending only on $`b`$ with the following properties for large $`p`$.

1. **Coverage.** Every residue has $`t_b(p,x)\le L/(W-3V-C)`$. Addition and multiplication of nonnegative integers already suffice.
2. **Exponential growth.** On a set of primes of relative density one, every eligible multiplier with $`t_b(p,x)\le L/(W-V+K_b)`$ has $`Y_n(x)\ge e^{cn}`$.
3. **Every-prime estimate.** At every sufficiently large prime, if a circuit for an eligible $`x`$ uses $`a`$ field operations and its radical orders have product $`E`$, set $`A=2^aE`$. Then
~~~math
       \frac1n\ln Y_n(x)\ \gg\ \frac{\ln(2+A)}{A}.
~~~
The constant is absolute. In particular a circuit using at most $`s`$ operations of orders bounded by $`b`$ has growth exponent at least an absolute constant times $`\ln(2+b^s)/b^s`$.

Thus for any fixed $`0<c'\le c`$, the remaining relative-density-one assertion $`Y_n(x)\ge e^{c'n}`$ for all eligible $`x`$ is equivalent to that assertion restricted to

~~~math
        \frac{L}{W-V+K_b}\lt t_b(p,x)\le\frac{L}{W-3V-C}.                 \tag{1}
~~~

The length of (1) is $`(2+o(1))LV/W^2`$, while its endpoints are each asymptotic to $`L/W`$. The number of residues inside this interval can nevertheless be large.

## Building one residue from a table of shifted digits

Set $`B=\lfloor L/W^3\rfloor`$ and $`k=\lfloor W\rfloor`$. A representative $`z\in[0,p)`$ has at most $`t=\lceil L/\ln B\rceil`$ base-$`B`$ digits. Prepare the table of $`jB^i`$ for $`0\le j<B`$ and $`0\le i<k`$, together with $`B^k`$. Build the first row by adding one repeatedly and keep $`B`$ as well. From each available $`B^i`$, repeated additions of that value produce the next row of digits and its last multiple $`B^{i+1}`$. The setup takes at most $`kB`$ operations. Entries can be reused. The case $`z=0`$ uses the initial zero.

Partition the digits into consecutive blocks of $`k`$ starting at the low end. A block of $`h`$ digits needs at most $`h-1`$ additions of already computed table entries. If there are $`u`$ nonempty blocks, forming them costs at most $`t-u`$ additions. Horner evaluation of the $`u`$ blocks in base $`B^k`$ takes $`2(u-1)`$ further operations. This gives at most

~~~math
                 t+\lceil t/k\rceil+kB
                    =\frac{L}{W-3V}+O(L/W^2)
~~~

operations. Indeed $`\ln B=W-3V+O(W^3/L)`$, and each overhead term on the left is $`O(L/W^2)`$. Enlarging an absolute $`C`$ proves the upper endpoint in (1). Only the Horner steps require multiplication. All of them multiply by the **same** integer $`B^k`$, and there are at most $`(1+o(1))L/W^2`$ such steps. All intermediate integers are below $`p`$ for large $`p`$. Indeed the table entries are at most $`B^k=\exp(O(W^2))`$ and the Horner prefixes, including each scaled prefix before its next block is added, are at most the chosen representative. Consequently in (1) one can restrict the upper coverage requirement to circuits over nonnegative integers with at most $`2L/W^2`$ multiplications by this single preassigned constant, built within the same circuit.

## Growth below the lower endpoint

On $`X<p\le2X`$ put $`L_0=\ln X`$, $`W_0=\ln L_0`$, $`V_0=\ln W_0`$. For circuits with at most $`s`$ steps of bounded radical order the catalogue theorem bounds the number of primes admitting an eligible output with $`Y_n(x)< e^{cn}`$ by

~~~math
          \exp\{s\ln(s+2)+O_b(s+1)+O(L_0/W_0)\}.
~~~

The constant $`c`$ is independent of $`b`$. This uses a common list of possible small-measure polynomial lifts of slow outputs, and counts a circuit and all its algebraic conjugate outputs before choosing the prime. [Circuit count and resultant bound](ordinary-subset-growth-for-iterated-sums-products-and-radicals-in-a-prime-field.md#counting-all-outputs-at-once)

For $`s=\lfloor L_0/(W_0-V_0+K_b)\rfloor+1`$ one has $`\ln(s+2)=W_0-V_0+o(1)`$. For $`K_b`$ large enough the last display is at most $`X\exp(-L_0/W_0)`$, which is $`o(X/\ln X)`$. The extra step absorbs the variation of the prime-dependent threshold on the dyad, since its derivative with respect to $`L`$ tends to zero. Summing the dyadic exceptions proves the density-one assertion. At an individual prime the same description count before prime sieving also bounds the number of attainable residues by $`\exp(s\ln(s+2)+O_b(s+1))`$, including the at most $`b^s`$ possible choices at radical gates of each description. Increasing $`K_b`$ if necessary, at most $`p\exp(-L/W)`$ residues lie below (1). Restriction to (1) saves circuit lengths without making the whole candidate set small.

## A logarithmic rate from one solvable lift at every prime

Let $`v=(\ln Y_n(x))/n`$. If $`v`$ is below a small enough absolute constant, the observed-atom inverse theorem supplies a monic irreducible nontorsion unit polynomial $`P`$ reducing to zero at $`x`$. Its degree $`d`$ and logarithmic measure $`H`$ satisfy

~~~math
             d\ll nv/\ln(2/v),\qquad H\ll v.
~~~

Indeed the largest word atom has probability at least the reciprocal support size. A cyclotomic lift has native order at least the modular order, hence at least $`n`$. The cyclotomic prefix estimate used in that theorem would give an absolute positive rate, excluding this possibility for small $`v`$. [Observed-atom inverse](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Nontorsion lift at this order cutoff](ordinary-subset-growth-for-iterated-sums-products-and-radicals-in-a-prime-field.md#excluding-simultaneous-reductions)

Lift the circuit to characteristic zero at a place over $`p`$. Inductively, all values so far lie in a field of degree at most the product of the radical orders used, and this field is contained in a solvable Galois extension. Each field operation can at most double the maximum previous absolute logarithmic height and add $`\ln2`$, and a root gate cannot increase that maximum. Consequently the output $`\alpha`$ has degree $`e\le E`$ and height $`h(\alpha)\le(2^a-1)\ln2`$. For $`v`$ sufficiently small the solvable splitting-field gap implies that the primitive integral minimal polynomial $`Q`$ of $`\alpha`$ has no common root with $`P`$. Both reductions vanish at $`x`$, so $`p`$ divides the nonzero resultant. The archimedean bound gives

~~~math
       \ln p\le de(\ln2+h(\alpha))+eH
                    \ll nAv/\ln(2/v)+Ev .
~~~

[Resultant estimate for lifts with denominators and solvable splitting-field gap](ordinary-subset-growth-for-iterated-sums-products-and-radicals-in-a-prime-field.md#excluding-simultaneous-reductions)

If the first term contributes a fixed fraction of $`\ln p`$, then $`v\gg\ln(2+A)/A`$. To see this it suffices to consider $`v\le A^{-1/2}`$, when $`\ln(2/v)\gg\ln(2+A)`$, since the other case is already stronger up to an absolute constant. If the second term does so, $`v\gg n/E`$ gives the result for $`\ln(2+A)\le 2n`$. For larger $`A`$ the elementary lower bound $`v\ge(\ln2)/n`$ suffices. This proves the every-prime claim. The unknown fixed positive bound across interval (1) remains necessary for the full problem.
