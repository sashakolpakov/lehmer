# The last digit gain at arbitrarily slow depths

## A test using two ordinary counts

Write $`A_w(x;M)`$ for the set of ordinary binary sums of the first $w$ powers of $x$, starting at exponent zero, modulo $M$. Let $p$ be an $n$-bit prime. Use the [initial tests on the first digit](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#an-input-which-is-already-nearly-injective), including $`\mathrm{ord}_p(x)>p^{1/3}`$. Take **any** integer depths $a=a(n)\to\infty$ with $a\le n$, and any nonnegative function $\rho(a)=o(a)$. For a positive integer $C$ take $w=Can$. Test the gain at the last digit without changing the word length,

~~~math
     \boxed{\displaystyle
     \ln\frac{|A_w(x;p^a)|}{|A_w(x;p^{a-1})|}
                        \ge n\exp(-\exp(\rho(a))).}                  \tag{1}
~~~

**Theorem.** Uniform exponential growth of the ordinary binary sums at every sufficiently large bit length and every multiplier of order at least the bit length is equivalent to the following. For some fixed $C$ and an unbounded sequence of bit lengths, a fraction tending to one of the primes satisfy (1) for every passing lift $x\bmod p^a$.

Indeed under uniform growth, [full coverage at a constant multiple of the bit length](one-binary-polynomial-constant-on-the-lifts-of-a-residue.md) gives the full log gain $\ln p$ for some $C$ at all sufficiently large primes. This suffices since $\rho\ge0$.

If growth fails, fix **any** $C$. There are $c,\delta>0$ and an integer $`a_0`$ such that for each sufficiently large $n$, at least a fraction $\delta$ of the primes have a compatible sequence of passing lifts satisfying

~~~math
      \boxed{\displaystyle
          0\le\ln\frac{|A_w(x;p^a)|}{|A_w(x;p^b)|}
                   \le n\exp(-\exp(ca))
                   \qquad (a_0\le a,\quad a/2\le b\le a).}          \tag{2}
~~~

In particular the whole last half of the digits together give less than the gain in (1), for all sufficiently large $a$. When $a/\ln\ln n\to\infty$, even the demand that the last digit **double** the count is equivalent to uniform growth under the same quantifiers. The lower bound (1) remains unproved.

## The lattice in the space of distinct readings

Assume growth fails. Fix a nontorsion algebraic unit $\alpha$ of log Mahler measure $`H<1/(100C)`$, degree $d$ and minimal polynomial $P$. Use the [construction passing all initial tests](full-binary-growth-from-the-first-digit-to-an-arbitrarily-slow-depth.md#a-lift-passing-all-the-initial-tests). At a positive fraction of primes it gives a prime $`n<k\le4n`$, an irreducible $F=P(X^k)$ of degree $D=kd$ with root $\beta$ satisfying $\beta^k=\alpha$, and a simple root of $F$ modulo $p$ passing the tests. Lift this root compatibly to all depths by the nonzero derivative. Throughout, $`a_0`$ may be increased depending on $C$ and $\alpha$. In particular $w\ge D$.

At $v=w,2w$ let $`T_v`$ be the lattice of integral multiples of $F$ fitting on the $v$ sites, and $`\Lambda_v`$ the lattice of relations at $x$ modulo $p^b$ on the same sites. Thus $`T_v\subseteq\Lambda_v`$, and $`T_v`$ is primitive in $\mathbb Z^v$ by monic division. Use Euclidean covolumes in lattice spans. With $t=a/(400d)$ we have

~~~math
             \ln\det T_{2w}+tD
          \le 2wH+\tfrac12kd\ln(2Ca+1)+tD\lt b\ln p.                   \tag{3}
~~~

Indeed the residue classes of sites modulo $k$ split $`T_{2w}`$ orthogonally into shift lattices for $P$ on at most $2Ca+1$ positions each. At length $l\ge d$ the log covolume is at most $lH+(d/2)\ln l$. By [complementary minors](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) it is the log row volume of the power remainders. Changing to the $d$ embedding rows multiplies volume by the square root of the absolute discriminant, at least one. Apply Hadamard to those rows. The middle term in (3) is $o(an)$ uniformly as $a\to\infty$, while $2wH+tD\le 3an/100$.

Let $\pi$ be orthogonal projection off $`T_w`$ and put $`\Gamma=\pi\Lambda_w`$, of rank $D$. We claim

~~~math
          \det U\ge e^{t h}\qquad
             (U\subseteq\Gamma,\quad \mathrm{rank}\,U=h).             \tag{4}
~~~

At each width $v$ minimize

~~~math
           \ln\det R+t(v-\mathrm{rank}\,R)
                    \quad\text{over }T_v\subseteq R\subseteq\Lambda_v
~~~

with greatest rank at ties. These minima exist by discreteness of squared determinants for integral lattices. Every shift of the minimizer at $w$ fitting at $2w$ lies in the minimizer there. Indeed the intersection of that shift with the longer minimizer, shifted back, is an admissible short trial since it contains $`T_w`$. The sum is an admissible long trial. Each minimizer is saturated in its modular lattice by minimality. The shifted short minimizer is primitive there in the longer modular lattice too, since the kernel supported on its interval is exactly the shifted short modular lattice. The determinant of the sum times that of the intersection is at most the product of the two original determinants, by extending bases of the intersection and projecting orthogonally. Rank is modular, so both trials minimize. The sum cannot increase rank at $2w$ by the tie rule or decrease determinant at equal rank, giving the inclusion.

By (3) the longer minimizer has positive codimension, since the full lattice $`\Lambda_{2w}`$ has determinant $p^b$. If the shorter minimizer had a row outside $`T_w`$, its first $D$ shifts beginning with shift zero would span the entire quotient $\mathbb Q[X]/(F)$ by irreducibility. Together with $`T_{2w}`$ this would force full rank at $2w$. Therefore $`T_w`$ itself minimizes. Adjoining lifts of a basis of $U$ multiplies its determinant by $\det U$, proving (4).

## Counting pairs of distinct algebraic readings

Put $`B=\pi\{0,1\}^w`$. Its points correspond exactly to distinct readings at $\beta$, since the integer kernel of $\pi$ is $`T_w`$. Reduction modulo $p^b$ identifies precisely the points in the same coset of $\Gamma$. For $Y$ uniform on $B$ and $L=\lceil w/k\rceil$, we have

~~~math
     \mathbb E\exp\langle v,Y-\mathbb EY\rangle
                       \le \exp(L\|v\|^2/8).                         \tag{5}
~~~

Indeed $\pi$ respects the orthogonal splitting by residue classes modulo $k$. The set $B$ is a Cartesian product and the uniform law on its **distinct points** makes the blocks independent. Each block has diameter at most $\sqrt L$ by orthogonal contraction. A real variable in an interval of length $h$ has centered log moment generating function at parameter one at most $h^2/8$, since the second derivative at any parameter is a tilted variance at most $h^2/4$. Apply this to the blocks of the linear form and add.

For $\gamma\in\Gamma$ sum over pairs $y,y-\gamma\in B$. Writing $\mu=\mathbb EY$, the geometric mean of $\exp\langle v,y-\mu\rangle$ and $\exp\langle -v,y-\gamma-\mu\rangle$ is $\exp(\langle v,\gamma\rangle/2)$. Cauchy–Schwarz and (5), with $v=2\gamma/L$, give

~~~math
                \frac{|B\cap(B+\gamma)|}{|B|}
                 \le e^{-\|\gamma\|^2/(2L)} .
~~~

Summing over $\Gamma$ counts ordered pairs in common cosets. Cauchy–Schwarz on the coset sizes and the [weakly stable Gaussian bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-t}\Gamma$ from (4) give, for an absolute $`c_1>0`$,

~~~math
   \ln\frac{|B|}{|A_w(x;p^b)|}
         \le\ln\sum_{\gamma\in\Gamma}e^{-\|\gamma\|^2/(2L)}
         \le -D\ln\big(1-\exp(-c_1 e^{2t}/L)\big).
~~~

Since $L\le Ca+1$, $D\le4nd$ and $t=a/(400d)$, this is at most $n\exp(-\exp(ca))$ for some $c>0$ and all sufficiently large $a$. Reduction to $p^a$ gives at most $`|B|`$ values. This proves (2).
