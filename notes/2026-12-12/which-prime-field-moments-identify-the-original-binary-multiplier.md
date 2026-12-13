# Which prime-field moments identify the original binary multiplier

Let $`p>3`$ be prime, $`2\le n\le p-2`$, and $`X=\sum_{j=0}^{n-1}e_j x^j`$ for independent fair bits in $`\mathbb F_p`$ and $`x\ne0`$. Expectations in this note sum the word multiplicities in $`\mathbb F_p`$ and divide by $`2^n`$. If $`\mathop{\mathrm{ord}}_p(x)>n`$, the mean and variance recover $`x`$ exactly. If the endpoints are reported in unknown affine coordinates $`Y=a+cX`$ with $`c\ne0`$, the centered moments of orders two, four and six recover $`x`$ up to $`\{x,-x,x^{-1},-x^{-1}\}`$ whenever $`\mathop{\mathrm{ord}}_p(x^2)>n+1`$. There is no restriction on a competing multiplier. Both bounds apply at every eligible prime for long-order inputs at $`n=\lfloor\log_2p\rfloor`$.

The known singular-value theorem identifies the four possibilities from one exact complex algebraic number. The formulas here use only a fixed number of residues modulo $`p`$. They refer to the measured endpoint of the fair binary word. A list of fiber sizes with their endpoint coordinates removed does not specify these moments. [One singular value of the binary affine walk](../../solved-conjectures/research/lehmer-mahler-measure/one-singular-value-identifies-a-high-order-binary-affine-walk.md) · [Uniform weights on the occupied residues](recovering-a-slow-multiplier-from-the-affine-shape-of-its-original-support.md#one-fourier-modulus-of-the-uniform-law-on-occupied-residues)

## Recovering the multiplier in its given coordinates

Put $`G_m(z)=1+z+\cdots+z^{m-1}`$, $`S=2\mathbb E X=G_n(x)`$ and $`Q=4\mathop{\mathrm{Var}}(X)=G_n(x^2)`$. The elementary geometric identities give

```math
 x(S^2-Q)=S^2+Q-2S,\qquad
 (1+x)(S^2-Q)=2xG_{n-1}(x)G_n(x).
```

For instance $`(1+x)Q=S(1+x^n)`$ and $`x^n=1-(1-x)S`$ give the first identity, and adding $`S^2-Q`$ gives the second. Under the stated order bound neither geometric sum vanishes, so division recovers $`x`$. If some other multiplier gives the same pair $`S,Q`$, the polynomial identity above recovers the same residue from that pair.

## Three centered moments in unknown affine coordinates

Form $`W=2(Y-\mathbb E Y)`$ and let $`m_i=\mathbb E W^i`$. Define the three quantities

```math
 S_1=m_2,\qquad S_2=(3m_2^2-m_4)/2,\qquad
 S_3=(m_6-15m_4m_2+30m_2^3)/16.
```

Then $`S_k=c^{2k}G_n(z^k)`$ for $`k=1,2,3`$ and $`z=x^2`$. Indeed $`W`$ is a sum of independent symmetric signs times $`c x^j`$. Its second, fourth and sixth cumulants equal respectively the sum of the squared step sizes, minus twice the sum of their fourth powers, and sixteen times the sum of their sixth powers. These identities follow by expanding the moments over the integers and reducing at $`p`$, including $`p=5`$.

Put $`D=4S_1S_3-S_1^4-3S_2^2`$. Whenever $`D\ne0`$ one has

```math
 z+z^{-1}=\frac{2(3S_2^2-2S_1S_3-S_1^4)}{D}.
```

Every term in the fraction scales by $`c^8`$. To verify the identity, work first in the rational function field with indeterminate $`z`$ and take $`c=1`$. Write $`w=z^n`$, $`A=(1-z)/(1+z)`$, $`B=(1-w)/(1+w)`$, $`R=S_2/S_1^2`$ and $`T=S_3/S_1^3`$. Substituting the geometric sums gives

```math
 R=A/B,\qquad T=R^2(3+B^2)/(3+A^2),\qquad
 (T-1)A^2=3(R^2-T).
```

Using $`z+z^{-1}=2(1+A^2)/(1-A^2)`$ proves the formula. Its cross-multiplied form is an integral Laurent polynomial identity and therefore continues to hold at every $`z\in\mathbb F_p^\times`$, including substitutions at which an intermediate denominator vanishes. The recovered value determines $`z`$ up to inversion. Taking the square roots yields exactly the listed possibilities for $`x`$. Conversely signs of the odd bits and reversal of sites produce translations and dilations carrying the word laws through the four choices, so affine-invariant data cannot distinguish them.

## Exactly when the denominator vanishes

In the same rational function field one has

```math
 (1+z)^2(1+z+z^2)D
 =-12c^8 z^2G_{n-1}(z)G_n(z)^2G_{n+1}(z).
```

Indeed $`D/S_1^4=(T-1)(1-A^2)`$ at $`c=1`$, and the geometric sums give $`G_n(z^3)-G_n(z)^3=-3zG_{n-1}(z)G_n(z)G_{n+1}(z)/(1+z+z^2)`$. Clear the denominators and restore the factor $`c^8`$. For $`q=\mathop{\mathrm{ord}}(z)>3`$, $`D=0`$ precisely when $`q`$ divides at least one of $`n-1,n,n+1`$. In particular $`q>n+1`$ suffices. For $`q=1`$ the value is $`c^8n^2(1-n^2)`$. At $`q=2`$ it is $`-3c^8n^2`$ for even $`n`$ and $`3c^8(1-n^2)`$ for odd $`n`$. These cases have nonzero denominator in the given interval of widths. For $`q=3`$ the three residue classes of $`n`$ modulo three give respectively $`0`$, $`4c^8(n-1)`$ and $`-4c^8z^2(n+1)`$, covering the remaining orders. The formula recovers each multiplier wherever its denominator is nonzero, even if a competitor has low order.

## Reading the width as well as the multiplier

Neither reconstruction fraction contains $`n`$. In the affine-coordinate result with $`q>n+1`$, the data recover $`n\bmod q`$ even when the width is concealed. Choose either of the two recovered values of $`z`$ and put $`A=(1-z)/(1+z)`$, $`R=S_2/S_1^2`$. Then

```math
 z^n=(R-A)/(R+A).
```

Indeed $`R=A(1+z^n)/(1-z^n)`$ by the geometric sums, so the denominator $`R+A=2A/(1-z^n)`$ is nonzero. The other choice of $`z`$ reverses both the base and the recovered group element and hence gives the same discrete logarithm modulo $`q`$. In particular the width is uniquely specified when known to be less than $`q`$. A competitor at a different width with matching data has the same four multiplier choices by the Laurent polynomial identity and the same width modulo $`q`$ by this last formula. The sums $`G_n(z^k)`$ for $`k=1,2,3`$ are periodic in $`n`$ with period $`q`$ when $`q>3`$, since each complete period has sum zero. Thus multiple complete periods cannot be detected by these centered moments.
