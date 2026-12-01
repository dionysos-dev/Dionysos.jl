# Journal version, v2: plan

State on 2026-11-27. This folder starts from a copy of [`../HSCC2027_paper/`](../HSCC2027_paper/), the
HSCC 2027 submission, which stays frozen as the baseline of the blue marks. The first journal draft,
[`../HSCC2027_journal_paper/`](../HSCC2027_journal_paper/) (v1), is archived and not reused. The
architecture below is the one discussed with Virginie, cleaned, with the points I challenge in
Section 3 of this plan and the decisions left to you in its Section 5. Elsewhere, "Section $k$"
means a section of the v2 paper, and "HSCC Section $k$" a section of the conference paper.

## 1. Principle

The construction takes a set of matrices $\mathcal A$ and a labelled graph $\mathcal G$ that carries
a graph-based Lyapunov function (GLF). It never sees the language $\mathcal L_c$ of the plant. The plant
enters only through two inclusions between $\mathcal L_c$ and the language of $\mathcal G$, which
decide whether the computed sets answer synthesis, verification or both.

Ground rules for this pass:

- Black text is verbatim HSCC, blue (`\jnew`) is new or changed, moved text stays black and is
  listed on the changes page.
- The specification layer is the HSCC one: co-safe formulas in which $\pi_D$ appears only in
  $\psi'\,\mathcal U\,\pi_D$, with the terminal pair $(\mathcal D_1,\mathcal D_2)$.
- Complexity and the rotation family are empty sections. No new experiments: the HSCC ones are moved.
- Every term comes from the literature (table in Section 4 of this plan). New text avoids "lift".

## 2. Target structure

**1. Introduction.** HSCC Section 1. Blue only where the extension makes the text false: the problem
box, the contributions paragraph, one paragraph on constrained switching. No experiments.

**2. Preliminaries.**

- **2.1 Transition systems and system relations.** HSCC 2.1, unchanged.
- **2.2 Languages and graphs.** New, except the path-complete, complete and co-complete definitions
  and $\mathcal G_0$, moved from HSCC 2.2.1.
  - Alphabet $\langle M\rangle$, words, length $|w|$, empty word $\epsilon$, Kleene closure
    $\langle M\rangle^*$, languages $\mathcal L\subseteq\langle M\rangle^*$, prefix-closed and extendable
    languages, $A_w:=A_{w_k}\cdots A_{w_1}$.
  - Labelled graph $\mathcal G=(S,E)$ with $E\subseteq S\times\langle M\rangle\times S$ (HSCC
    convention $(s,m,d)$), paths, the language $\mathcal L(\mathcal G,I)$ of the paths that start in
    $I\subseteq S$, and $\mathcal L(\mathcal G):=\mathcal L(\mathcal G,S)$.
  - Path-complete, i.e. $\mathcal L(\mathcal G)=\langle M\rangle^*$. Complete, co-complete,
    $\mathcal G_0$ with Figure 1. The De Bruijn graph of order $k$ (nodes: the last $k$ modes;
    complete) and its dual (nodes: the next $k$ modes; co-complete). Figure 2(b), the graph of the
    running example, is the De Bruijn graph of order 1 on $\langle 2\rangle$, and the co-complete
    certificate of HSCC Section 8 is its dual. Figure 2(c) is redrawn as this dual, with edges
    $(a,1,a)$, $(a,1,b)$, $(b,2,b)$, $(b,2,a)$: the HSCC figure shows another co-complete graph, with
    edges $(a,1,a)$, $(a,1,b)$, $(a,2,b)$, $(b,2,a)$, which no experiment uses. The generalised De Bruijn graphs of [VD_2024]
    Definition 6.11, which mix past and future modes, come back only if the complete versus co-complete part of 8.1.1 or the rotation family
    uses them. Restricting a De Bruijn graph to the words of $\mathcal L_c$ is a different object (a
    higher block presentation in symbolic dynamics); check the name used in [DRJ_2024] before using it.
- **2.3 Switched systems and stability.** The opening of HSCC 2.2, generalised.
  - Definition of a constrained switched linear system $(\mathcal A,\mathcal L_c)$: equation (1)
    driven by switching signals admissible for $\mathcal L_c$, i.e. whose finite prefixes all lie in
    $\mathcal L_c$. Arbitrary switching is the case $\mathcal L_c=\langle M\rangle^*$, and "switched
    system" covers both.
  - Stability and asymptotic stability over a language: the HSCC definitions with "every admissible
    $\sigma$".
  - The constrained joint spectral radius
    $\rho(\mathcal A,\mathcal L):=\limsup_{k}\max\{\|A_w\|^{1/k}\mid w\in\mathcal L,\ |w|=k\}$, the JSR
    for $\mathcal L=\langle M\rangle^*$, and the stability characterisation.
  - **2.3.1 Graph-based Lyapunov functions.** HSCC Definition 2.3 on any graph.
    - Definition: a family $\{V_s\}_{s\in S}$ satisfying the Lyapunov inequalities on every edge of
      $\mathcal G$; their set is $\mathrm{GLF}(\mathcal G,\mathcal A)$. The sublevel sets and their
      geometric reading stay black.
    - Theorem: if $\mathrm{GLF}(\mathcal G,\mathcal A)\neq\emptyset$, then $(\mathcal A,\mathcal L(\mathcal G))$
      is stable.
    - Corollary: if moreover $\mathcal L_c\subseteq\mathcal L(\mathcal G)$, then
      $(\mathcal A,\mathcal L_c)$ is stable.
    - Remark: the converse, which shows that the oracle of 2.4 has an input whenever one can exist
      (challenge C15).
  - **2.3.2 Path-complete Lyapunov functions.** Arbitrary switching, from HSCC 2.2.1 and 2.2.2.
    - A CLF is a GLF on $\mathcal G_0$. A PCLF is a GLF on a path-complete graph, so HSCC Definition 2.3
      becomes this special case. The corollary with $\mathcal L_c=\langle M\rangle^*$ is the theorem of
      [AJPR:14].
    - The induced CLF, HSCC Theorem `th:induced_common`, unchanged.
- **2.4 Polyhedral graph-based Lyapunov functions.** HSCC 2.2.3 and HSCC Section 3, merged (decided
  2026-11-27). The LP is a tool that supplies the certificate, and the problem should follow the
  preliminaries directly; a section between them would break the line of the paper.
  **Revised on 2026-11-28 (structure pass), final state:** 2.4 holds the certificates only (the
  definition, existence by `rem:glf-converse`, the facet motivation, which is the opening of HSCC
  Section 3, the conic partitions, `cor:generalized-pclf` and the oracle). Section 5 and
  `thm:main` hold for any GLF, and 5.4 "Polyhedral pieces" (the HSCC 2.2.3 title) holds the
  computation: semilinear sets, the polyhedral pre-image, exactness of every step when the regions
  are semilinear, complexity in facets, quadratic pieces through semialgebraic sets [BPR_2006], and
  the iCLF paragraph. Reason (the user's): the construction is general, and polyhedral pieces are
  what makes it computable, with a cost in facets; certificate material in Section 5 drowned its
  message. Tried and dropped the same day: everything polyhedral in 5.1 (1.5 columns of LP before
  the slices), and a separate Section 8 for the LP (one column, a single Corollary with a proof
  sketch, template complexity after Section 7). A separate section would need a full proof, the
  bisection as an algorithm, the choice of the conic partitions and experiments on templates.
  "Semilinear" is no longer in Section 3 or the notation: it is defined in 5.4, its first use.
  - The pieces $V_s(x)=\|L_sx\|_\infty$ and semilinear sets (HSCC 2.2.3, GLF in place of PCLF), and
    the HSCC paragraph on why the induced CLF is not built in the polyhedral setting.
  - The opening of HSCC Section 3 shrinks to one sentence on why the number of facets matters,
    without its reference to the later construction.
  - The conic partitions and Corollary `cor:generalized-pclf`, on any graph, since its proof uses
    only the edges. Title "Extension of [lazar2010infinity, Theorem IV.1] to GLFs", with the
    conference paper cited if HSCC accepts it. Proof: the HSCC sketch, in black; a full proof, if
    wanted, goes to an appendix.
  - Correction, in blue: the converse (i)$\Rightarrow$(ii) fails without the hypothesis that every row
    of $L_s$ is active on an open cone, i.e. defines a facet of the unit ball. Condition (b) makes row
    $i$ maximal on $\mathcal C_i^{(s)}$, whose interior is nonempty, so a row that is never active on
    an open set admits no cone, although (i) may hold. The HSCC statement omits this hypothesis.
  - The LP with bisection on $\gamma$ is the oracle $O(\mathcal G,\mathcal A)$: it returns a polyhedral
    $V\in\mathrm{GLF}(\mathcal G,\mathcal A)$ or fails for the chosen template. Then the existence
    remark of C15.

**3. Problem formulation.** HSCC Section 4, generalised.

In the HSCC order, which is also the order of your sketch once the data that $\mathcal T^c$ needs are
stated:

- Regions $R_i$, pairwise disjoint, and the terminal pair $(\mathcal D_1,\mathcal D_2)$ with (T1).
  HSCC text, with the changes of C9.
- The embedding transition system $\mathcal T^c$ of $(\mathcal A,\mathcal L_c)$ (D3). Its observation
  map reads the regions and $\mathcal D_1$ only, and is a function because
  $\mathcal D_1\cap R_i=\emptyset$, which follows from (T1). $\mathcal D_2$ does not enter it.
- The formula class, HSCC text. It belongs to the problems, not to $\mathcal T^c$. Its HSCC
  justification, "since every trajectory ends in $\mathcal D_1$ and visits no region afterwards", is
  false for Problem 1 on an unstable plant; it is reworded in blue for a trajectory that reaches
  $\mathcal D_1$ and visits no region afterwards.
- Problem 1 (synthesis): compute $\mathcal X^\exists(\mathcal L_c)$ on a given compact $\mathcal X$,
  together with a map $\Omega$ that assigns to each of its points a switching signal admissible for
  $\mathcal L_c$ whose trajectory satisfies $\varphi$.
- Problem 2 (verification): compute $\mathcal X^\forall(\mathcal L_c)$ on $\mathcal X$, under (T2) for
  $\mathcal L_c$.
- Added 2026-11-28: Lemma `lem:sequences` (the argument on formulas of HSCC Theorem 5.3, isolated:
  sequences that agree before a step, read no region after it and eventually read $\pi_D$ forever
  satisfy the same formulas of the class) and Corollary `cor:terminal-independence` (under
  asymptotic stability over $\mathcal L_c$, $\mathcal X^\exists(\mathcal L_c)$ and
  $\mathcal X^\forall(\mathcal L_c)$ are the same for every terminal pair with (T1) and (T2)).
- Two problems instead of the HSCC Problem 1 (a) and (b), as in your sketch, decided 2026-11-27: their hypotheses, their
  outputs and their applications differ, (T2) enters Problem 2 only, so that the unstable case of 8.2
  satisfies the assumptions of the problem it answers. Both ask for the exact set. When $\mathcal G$
  does not match $\mathcal L_c$, the corollaries of Section 4 say that the method returns a subset,
  as a property of the method, not of the problem.

**4. Graph-augmented transition systems.** HSCC Section 5, generalised (D1). Since 2026-11-28 the
order is: the sets and $\mathcal T^a$, then 4.1 exactness and approximations (Theorem
`thm:graph-language`, the main result of the section, then `cor:approximations`), then 4.2 the
relations with $\pi_D$ hidden (Proposition `prop:relations`, which only the controller uses).
`prop:D1D2-invariance` follows `prop:terminal-pair` again, as in HSCC.

- Definition of $\mathcal T^a(\mathcal G,I)$ on the working set $\mathcal X^a$, for any graph.
- Lemma `lem:words`: the stability hypothesis is dropped. The proof needs that a trajectory which has
  entered $\mathcal D^a$ eventually enters $\mathcal D_1$; otherwise $\psi'\,\mathcal U\,\pi_D$ could
  hold in $\mathcal T^a$, which reads $\pi_D$ on $\mathcal D^a$, and fail in $\mathcal T^c$, which
  reads it on $\mathcal D_1$ only. HSCC took this from the asymptotic stability of the plant. Here it
  comes from the GLF along the given path, $V_{s_k}(x_k)\le\gamma^kV_{s_0}(x_0)\to0$, with
  $0\in\mathrm{int}(\mathcal D_1)$: a property of the certificate, not of the plant, which may be
  unstable (8.2).
- Theorem `thm:lifted-embedding-relations`, the two HSCC parts generalised (decided 2026-11-27).
  Fix $V\in\mathrm{GLF}(\mathcal G,\mathcal A)$ and initial points $x$ in the working set
  $\mathcal X_1$; hats denote the systems observed through the regions only.
  - (i) Relations between $\mathcal T^c$ and $\mathcal T^a(\mathcal G,I)$:

    | hypothesis | relation | HSCC case |
    | :--- | :--- | :--- |
    | $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$ | $\widehat{\mathcal T}^a\preceq_S^{\mathcal R}\widehat{\mathcal T}^c$ with $\mathcal R=\{((x,s),(x,w))\mid w$ labels a path of $\mathcal G$ from $I$ to $s\}$, hence $\preceq_B$ | the projection $((x,s),x)$ |
    | $\mathcal L_c\subseteq\mathcal L(\mathcal G,I)$ | $\widehat{\mathcal T}^c\preceq_B\widehat{\mathcal T}^a$, by König's lemma | the reverse inclusion by path-completeness |
    | $\mathcal L(\mathcal G,I)=\mathcal L_c$ | $\widehat{\mathcal T}^c\cong_B\widehat{\mathcal T}^a$ | $\widehat{\mathcal T}\cong_B\widehat{\mathcal T}^a$ for $\mathcal G$ path-complete |
    | $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$, and every node reached from $I$ by a word $w$ enables every mode $m$ with $wm\in\mathcal L_c$ | $\mathcal R$ is a bisimulation, $\widehat{\mathcal T}^a\cong_S\widehat{\mathcal T}^c$ | $\mathcal G$ complete |

    Under arbitrary switching the enabling condition is completeness. The co-complete case gives
    behavioural equivalence only, as in HSCC. Every state related by $\mathcal R$ lies in
    $\mathcal X^a$, since $V_s(x)\le\tau_{\mathcal X}$ at every $s\in I$ and the GLF keeps the bound
    along every path. The simulation into $\mathcal T^c$ needs $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$
    only, because the history system accepts every admissible continuation; the reverse simulation
    needs the enabling condition, which the counterexample of C6 violates.
  - (ii) With $\pi_D$ observed: the $\exists$ and $\forall$ equivalences of HSCC, so that
    $\mathcal T^a(\mathcal G,I)$ answers Problems 1 and 2 exactly for the language
    $\mathcal L(\mathcal G,I)$. The HSCC remark that $\cong_B$ fails once $\pi_D$ is observed stays.
  - Remark, the constraint-state view of D3: if $\mathcal G_c$ is deterministic and
    $\mathcal L_c=\mathcal L(\mathcal G_c,\{c_0\})$, the enabling condition holds for
    $\mathcal G=\mathcal G_c$, so $\mathcal T^c\cong_S\mathcal T^a(\mathcal G_c,\{c_0\})$: the history and
    the constraint state are bisimilar.
- Lemma: monotonicity of $\mathcal X^\exists$ and $\mathcal X^\forall$ in the language.
- Corollary (synthesis), which answers Problem 1 when $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$,
  and corollary (verification), which answers Problem 2 when
  $\mathcal L_c\subseteq\mathcal L(\mathcal G,I)$, both exactly under equality. Summarised by the table
  of C7.

**5. Finite bisimulation construction.** HSCC Section 6 with GLF in place of PCLF, the working set of
Remark `rem:working-set` as the main formulation, and the examples moved to Section 8. Theorem
`thm:bisimulation-construction` unchanged. The propositions of HSCC 6.1 generalise differently:

| HSCC result | v2 |
| :--- | :--- |
| `prop:lifted-terminal-invariance` | any graph, on $\mathcal X^a$ |
| `prop:terminal-pair` | (T1) always; (T2) under $\mathcal L_c\subseteq\mathcal L(\mathcal G)$ |
| `prop:D1D2-invariance`, `rem:general-terminal-structure` | through the iCLF, so under arbitrary switching only, said in blue |
| Algorithm `alg:pclf-bisimulation`, "Path-complete finite bisimulation construction" | retitled |

**6. Synthesis and verification.** HSCC Section 7. It closes the chain from the quotient to the
problems (decided 2026-11-27):

| link | provided by |
| :--- | :--- |
| $\mathcal Q\leftrightarrow\mathcal T^a(\mathcal G,I)$ | Theorem `thm:bisimulation-construction` (Section 5), bisimulation, so the behaviours from $(x,s)$ and from its cell coincide |
| $\mathcal T^a(\mathcal G,I)\leftrightarrow$ the problems for $\mathcal L(\mathcal G,I)$ | Theorem `thm:lifted-embedding-relations`(ii) (Section 4) |
| $\mathcal L(\mathcal G,I)\leftrightarrow\mathcal L_c$, Problems 1 and 2 | the monotonicity lemma and the two corollaries (Section 4) |

- The fixed point on the product of $\mathcal Q$ with a deterministic automaton for $\varphi$, giving
  $W^\exists$ and $W^\forall$: HSCC text, unchanged.
- Proposition `prop:exact`, the first two links: $\mathrm{conc}(W^\exists)$ and $\mathrm{conc}(W^\forall)$
  give $\mathcal X^\exists(\mathcal L(\mathcal G,I))$ and $\mathcal X^\forall(\mathcal L(\mathcal G,I))$ on
  $\mathcal X$, by a union and an intersection over $s\in I$.
- The finite-memory controller, whose memory is the automaton state and the graph node. It is
  admissible on the plant through the simulation $\mathcal R$ of row 1 of Theorem
  `thm:lifted-embedding-relations`(i) when $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$, which is
  where HSCC used its projection.
- Main theorem, closing the section: given $(\mathcal A,\mathcal L_c)$, $\varphi$ and $\mathcal G$ with
  a polyhedral GLF, Algorithm `alg:pclf-bisimulation` terminates, the computed sets are exact for
  $\mathcal L(\mathcal G,I)$, they answer Problem 1 when $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$
  and Problem 2 when $\mathcal L_c\subseteq\mathcal L(\mathcal G,I)$, both exactly under equality, and
  the controller is admissible for Problem 1. It cites the corollaries of Section 4 rather than
  repeating them, so that the result of the paper is one statement.
- Examples moved to Section 8.

**7. Size of the quotient** (titled "Complexity" until 2026-11-28). Empty. Since 2026-11-28 it is
subsection 5.5 (after 5.4 "Polyhedral pieces", before the implementation remarks): it analyses the
output of Algorithm 2 and uses the complexity of 5.4, and Theorem `thm:main` now leads straight
into the applications. Applications and Conclusion are Sections 7 and 8 since then; below they keep
their former numbers 8 and 9. Promote it back to a section after Section 6, titled "Memory versus
Geometry" and absorbing the rotation family of 8.1.2, if it grows into theory beyond Algorithm 2
(for instance a lower bound on every CLF against the nodes of a graph). **2026-11-29:** a section
after Section 6 now exists, as Section 7 "Choice of the Graph", while 5.5 stays in Section 5: 7.1 chooses
the graph by simulation (the constraint graph and its lifts), 7.2 "Memory versus geometry" holds
`prop:D1D2-invariance` and the rotation family. Applications and Conclusion are Sections 8 and 9.

**8. Applications.** Opens with the setup sentence of HSCC Section 8.

The main axis is the one of your sketch, stable against unstable, which matches the problems (both,
or synthesis only); arbitrary against constrained is the second axis (decided 2026-11-27).

- **8.1 Stable switched systems.** Problems 1 and 2.
  - 8.1.1 Arbitrary switching, comparison with [gol2014finite]. The comparison exists only here: GLB
    needs a common Lyapunov function, reached through the iCLF of a path-complete graph. Figure 3
    (both routes), then three parts under paragraph headings:
    1. The running example: HSCC Examples 1 to 3, Figures 4 to 6.
    2. Complete versus co-complete graphs: HSCC Section 8 (Table 1, Figures 7 and 8), the primal
       against dual comparison, with its reading in terms of memory and prediction [DRJ_2024].
    3. Memory versus geometry, the rotation family: empty. If it grows into propositions (the lower
       bound on every CLF), it becomes its own 8.1.2.
  - 8.1.2 Constrained switching, dwell time: empty (D5).
- **8.2 Unstable switched systems.** Problem 1 only. The argument of C8 as text, the example empty;
  the plant may be under arbitrary switching with a JSR of at least 1, or constrained. The choice of
  $\mathcal G_2$ is stated as a design choice, left to future work.

**9. Conclusion.** HSCC Section 9, with its future-work item on constrained switching replaced by the
choice of the stable sublanguage for synthesis on an unstable plant: how to pick $\mathcal G_2$, which
decides how much of $\mathcal X^\exists(\mathcal L_c)$ is recovered. Not the subject of this paper;
8.2 says it is a design choice and points to the conclusion (decided 2026-11-27).

## 3. Challenges to the sketch

**C1. Transition systems.** The sketch starts the preliminaries with languages. HSCC 2.1 must stay
first and unchanged: $\mathcal T^c$, $\mathcal T^a$, $\preceq_B$ and the quotients are built on it.

**C2. Notation $\mathcal A$, not $\Sigma$.** $\Sigma$ is the input set of a transition system in HSCC
Definition 2.1. $\mathcal A$ is the HSCC notation, and the thesis uses it as well ($\rho(\mathcal A)$,
[VD_2024] Chapter 2). Write $(\mathcal A,\mathcal L_c)$.

**C3. Finite words and infinite signals.** Languages are sets of finite words (the thesis uses
$\langle M\rangle^+$, which changes nothing here), while trajectories are driven by infinite signals.
A signal is admissible for $\mathcal L$ if all its finite prefixes lie in $\mathcal L$. Assume
$\mathcal L_c$ nonempty, prefix-closed and extendable. $\mathcal L(\mathcal G,I)$ has these properties
when $\mathcal G$ has no dead end. For a finite graph, König's lemma makes an inclusion of finite-word
languages equivalent to the inclusion of the admissible signals, which is the step HSCC already uses
in the proof of Theorem `thm:lifted-embedding-relations`.

**C4. Problem and method.** The sketch places $\mathcal T^a$, the relation theorem and the
corollaries in "Problem formulation". $\mathcal T^a$ belongs to the method, so I propose to keep the
HSCC boundary: Section 3 states the problem on $\mathcal T^c$ alone, and Section 4 introduces
$\mathcal T^a$ with the theorem and the corollaries. The content and its order are those of the
sketch (D1).

**C5. Direction of the relation theorem.** The sketch writes
$\mathcal T^a(\Sigma,\mathcal G)\le\mathcal T^c$ when $\mathcal L_c\subseteq\mathcal L(\mathcal G)$.
Under that inclusion, every admissible signal labels a path of $\mathcal G$, so $\mathcal T^a$
reproduces every behaviour of $\mathcal T^c$: $\widehat{\mathcal T}^c\preceq_B\widehat{\mathcal T}^a$,
the reverse direction. The inclusion $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$ gives
$\widehat{\mathcal T}^a\preceq_B\widehat{\mathcal T}^c$.

**C6. No simulation between graphs.** The behaviours from $x$ are the images of the admissible
signals, so a language inclusion gives a behavioural inclusion in one line. Simulation is stronger
than needed, and $\mathcal L_c\subseteq\mathcal L(\mathcal G)$ does not imply it when $\mathcal G$ is
nondeterministic. Take the edges $(s_0,1,s_1)$, $(s_1,1,s_1)$, $(s_0,1,s_2)$, $(s_2,2,s_2)$, with
$I=\{s_0\}$ and $\mathcal L_c=\mathcal L(\mathcal G,I)$. After the word $1$, the plant accepts both
$1$ and $2$, while each node reached by $1$ accepts only one of them. HSCC Theorem
`thm:lifted-embedding-relations` is already stated with $\preceq_B$, so the generalisation needs no
graph simulation, and the (C1)/(C2) machinery of v1 disappears.

**C7. Two steps instead of "approx".** The quotient answers $\mathcal T^a(\mathcal G,I)$ exactly, and
$\mathcal T^a(\mathcal G,I)$ has the behaviours of $(\mathcal A,\mathcal L(\mathcal G,I))$. The computed
sets are therefore $\mathcal X^\exists(\mathcal L(\mathcal G,I))$ and
$\mathcal X^\forall(\mathcal L(\mathcal G,I))$: the exact answers for the language of the graph, and
not approximations of anything. The plant enters through a monotonicity lemma: if
$\mathcal L\subseteq\mathcal L'$, then $\mathcal X^\exists(\mathcal L)\subseteq\mathcal X^\exists(\mathcal L')$
and $\mathcal X^\forall(\mathcal L')\subseteq\mathcal X^\forall(\mathcal L)$. The corollaries of the
sketch follow, together with the two inclusions it omits.

| relation | synthesis, $\exists$ | verification, $\forall$ |
| :--- | :--- | :--- |
| $\mathcal L(\mathcal G,I)=\mathcal L_c$ | exact | exact |
| $\mathcal L(\mathcal G,I)\subsetneq\mathcal L_c$ | sound, $\mathcal X^\exists(\mathcal L(\mathcal G,I))\subseteq\mathcal X^\exists(\mathcal L_c)$ | unsound, the computed set contains $\mathcal X^\forall(\mathcal L_c)$ |
| $\mathcal L(\mathcal G,I)\supsetneq\mathcal L_c$ | unsound, the computed set contains $\mathcal X^\exists(\mathcal L_c)$ | sound, $\mathcal X^\forall(\mathcal L(\mathcal G,I))\subseteq\mathcal X^\forall(\mathcal L_c)$ |

**C8. Application 2 is a statement about $\exists$.** The last line of the sketch writes
$\mathrm{approx}_\forall(\mathcal T^a(\mathcal G_2))=\mathcal X_\forall(\mathcal L(\mathcal G_2))\subseteq\mathcal X_\forall(\mathcal L_c)$.
The inclusion is reversed: a smaller language has fewer signals to check, so
$\mathcal X^\forall(\mathcal L(\mathcal G_2))\supseteq\mathcal X^\forall(\mathcal L_c)$. The inclusion that
holds is $\mathcal X^\exists(\mathcal L(\mathcal G_2))\subseteq\mathcal X^\exists(\mathcal L_c)$. The
claim "no GLF on any $\mathcal G_1$ with $\mathcal L(\mathcal G_1)=\mathcal L_c$" extends, by the
contrapositive of the corollary of 2.3.1, to every $\mathcal G_1$ with
$\mathcal L_c\subseteq\mathcal L(\mathcal G_1)$. For an unstable plant, no graph licenses
verification, and synthesis remains possible through a stable sublanguage. With
$\mathcal L_c=\langle M\rangle^*$ this is the case that neither HSCC nor [gol2014finite] can start.

**C9. The stability assumptions of HSCC Section 4 must go.** HSCC assumes asymptotic stability under
arbitrary switching, a compact forward invariant $\mathcal X$, and a terminal pair with (T1)
$\mathcal D_2\cap R_i=\emptyset$ and (T2) every trajectory from $\mathcal D_1$ stays in $\mathcal D_2$.
An unstable $(\mathcal A,\mathcal L_c)$ has no compact forward invariant neighbourhood of the origin,
and no $\mathcal D_2$ satisfies (T2), so Application 2 lies outside the HSCC problem. Proposed changes:

- $\mathcal T^c$ lives on $\mathbb R^n$, and Problems 1 and 2 ask for the sets on a given compact
  $\mathcal X$ that contains the regions, with no invariance.
- The working set of HSCC Remark `rem:working-set` becomes the main formulation. $\mathcal T^a$ lives
  on $\mathcal X^a$, which the GLF makes forward invariant, with $\tau_{\mathcal X}$ chosen so that
  $\mathcal X\subseteq\bigcap_s\mathcal P^{(s)}_{\tau_{\mathcal X}}$.
- Lemma `lem:words` uses the GLF along the path instead of the stability of the plant, and then
  holds on every path of $\mathcal G$.
- (T2) holds for $\mathcal L_c$ whenever $\mathcal L_c\subseteq\mathcal L(\mathcal G)$, by Proposition
  `prop:terminal-pair` with $\mathcal L_c$ in place of arbitrary switching. That is the only case in
  which verification is claimed, so (T2) is an assumption of Problem 2 only. Problem 1 does not need
  it, since $\mathcal D^a$ is forward invariant along the paths of $\mathcal G$.

Each "since $\mathcal X$ is forward invariant" of HSCC Section 6 becomes a statement on $\mathcal X^a$, in
about six places, in blue.

**C10. Initial constraint state (D2).** With $\mathcal L(\mathcal G)$ taken from every node, the
synthesis corollary lets the controller choose the initial node. When the constraint state of the
plant is fixed at time 0, as for a dwell time, $\mathcal L_c$ is the language from that state, and
$\mathcal L(\mathcal G)\subseteq\mathcal L_c$ fails even for $\mathcal G=\mathcal G_c$. Hence the
initial nodes $I\subseteq S$: $\mathcal L(\mathcal G,I)$, initial states
$\mathcal X^a\cap(\mathbb R^n\times I)$ in $\mathcal T^a$, and unions and intersections over $s\in I$ in
Proposition `prop:exact`. With $I=S$ this is HSCC.

**C11. HSCC Section 7 has no place in the sketch.** $W^\exists$, $W^\forall$, Proposition `prop:exact`
and the controller are needed. They stay as Section 6, after the construction.

**C12. Examples (D4).** The sketch moves every HSCC example to Section 8. Sections 5 and 6 then lose
their illustration. I follow the sketch unless you choose otherwise.

**C13. Application 1 shows arbitrary switching only.** Nothing would illustrate
$\mathcal L(\mathcal G,I)=\mathcal L_c\neq\langle M\rangle^*$, which is the case where both corollaries
are exact. I propose a placeholder 8.1.2 for a stable constrained plant, such as a dwell time where
every mode is stable and alternation is not (capsule E5) (D5).

**C14. The CJSR is a quantity.** The sketch defines it as a stability notion. Define
$\rho(\mathcal A,\mathcal L)$ and state the characterisation. Exponential stability over
$\mathcal L$ is equivalent to $\rho<1$ by an elementary argument. Equivalence with asymptotic stability for the
languages of finite graphs is to be checked in [PEDJ:16] and in Dai (2012), which is not yet in the
bib.

**C15. The oracle.** The LP is sound but not complete for a fixed template. If
$\rho(\mathcal A,\mathcal L(\mathcal G))<\gamma$, then
$V_s(x):=\sup_{w\in\mathcal L(\mathcal G,\{s\})}\gamma^{-|w|}\|A_wx\|$ is a GLF of rate $\gamma$ on
$\mathcal G$. The proof takes two lines. The statement is to be checked against [PEDJ:16] for
$\mathcal G=\mathcal G_c$ and against [Pepe19]. A polyhedral one exists for every rate above $\rho$
(to cite or prove). Algorithm
`alg:pclf-bisimulation` takes $V$ as input and never sees $\mathcal L_c$.

**C16. Title (D8).** "Path-Complete Abstractions of Switched Systems" no longer describes the method,
since $\mathcal G$ need not be path-complete.

## 4. Terminology and sources

| term | source |
| :--- | :--- |
| language, Kleene closure, admissible switching sequence, stability over a language | [VD_2024] Section 1.1, Definitions 1.5 and 1.8 |
| constrained switched (linear) system | [PEDJ:16], [VD_2024] Section 1.1 |
| constrained joint spectral radius | [PEDJ:16], Dai (2012) |
| labelled graph, path-complete graph | [AJPR:14] Definition 2.2, [VD_2024] Definitions 6.2 and 6.4 |
| complete, co-complete | [philippe2018path] Definition III.2 |
| $\mathcal G_0$, the CLF graph | [VD_2024] Section 6.2.1 |
| De Bruijn graph, dual De Bruijn graph | [deBruijn_1946], [VD_2024] Definition 6.10 |
| graph-based Lyapunov function | [DRJ_2024] Definition 13, [VD_2024] Section 6.2, HSCC 2.2.1 |
| PCLF, notation $\mathrm{PCLF}(\mathcal G,F)$ | [AJPR:14] Definition 2.3, [VD_2024] Definition 6.12 |
| stability over $\mathcal L(\mathcal G)$ from a GLF | [Thesis:MPhilippe], [VD_2024] Remark 6.16 |
| stability of a constrained system from $\mathcal L_c\subseteq\mathcal L(\mathcal G)$ | [athanasopoulos2019polyhedral], [PEDJ:16] |
| embedding transition system, augmented | [gol2014finite] Definition 3.1, HSCC Definition 5.1 |

$\mathrm{GLF}(\mathcal G,\mathcal A)$ follows the order of the thesis notation $\mathrm{PCLF}(\mathcal G,F)$.

## 5. Decisions for you

1. **D1.** Keep the problem on $\mathcal T^c$ alone in Section 3, and $\mathcal T^a$ in Section 4 (C4).
   Taken.
2. **D2.** Initial nodes $I\subseteq S$, with $I=S$ by default (C10). Taken. Without them, the
   synthesis claims assume that the controller chooses the initial constraint state. In the paper
   they are written $S_0$, as $Q_0$ for initial states, since HSCC indexes the regions by $I$.
3. **D3.** State of $\mathcal T^c$: the history, $(x,w)$ with $w\in\mathcal L_c$, initial states
   $\mathbb R^n\times\{\epsilon\}$, and $(x,w)\xrightarrow{m}(A_mx,wm)$ if $wm\in\mathcal L_c$. Taken.
   It works for every prefix-closed, extendable language, its behaviours from $x$ are the admissible
   signals by construction, and it is bisimilar to the HSCC $\mathcal T$ under arbitrary switching,
   through $(x,w)\mapsto x$. The constraint-state view $(x,c)$ becomes a remark in Section 4: if
   $\mathcal L_c=\mathcal L(\mathcal G_c,I_c)$, Theorem `thm:lifted-embedding-relations` with
   $\mathcal G=\mathcal G_c$ gives $\mathcal T^c\cong_B\mathcal T^a(\mathcal G_c,I_c)$, and
   $\cong_S$ when $\mathcal G_c$ is deterministic and $I_c=\{c_0\}$. The controller is admissible on
   the plant by the language argument alone (the dynamics are deterministic in $x$, and the closed
   loop produces the label of a path of $\mathcal G$ from $I$, which lies in
   $\mathcal L(\mathcal G,I)\subseteq\mathcal L_c$); Section 6 writes it with the simulation
   $\mathcal R$, which keeps the HSCC projection argument.
4. **D4.** Examples: all in Section 8, as in your sketch, or a running example kept in Sections 5
   and 6 for illustration, with the numbers in Section 8.
5. **D5.** The placeholder 8.1.2 for a stable constrained plant (C13). Taken.
6. **D6.** $\mathcal A$ rather than $\Sigma$ (C2). Taken.
7. **D7.** Two-column `article` at 10pt, and the authors Abate, Calbert, Debauche and Jungers. Taken.
8. **D8.** The title: kept for now, to be decided once the paper is drafted. Taken.

Taken on 2026-11-27: D1, D2, D3, D5, D6, D7 and D8. Open: D4 (default: your sketch, all examples
in Section 8). Products of graphs are not needed: no result uses them,
$\mathcal G=\mathcal G_c$ gives the exact case, and a graph with more memory can be given explicitly
where an application uses it.

## 6. The restructuring pass

Done on 2026-11-27: `main.tex` and `sections/00_changes.tex` to `09_conclusion.tex`, 18 pages with
the changes page, no error, no overfull box, no undefined reference. Choices made while writing, to
check: the pieces of a GLF are radially unbounded (needed by the stability proof and by
`lem:words`); `lem:konig` in 2.2; the facet hypothesis is stated in (i) of
`cor:generalized-pclf`, and whether [lazar2010infinity, Theorem III.6] covers duplicated rows (resolved 2026-11-28: rows equal up to sign share their active set, which the proof now splits; $L_b$
of the running example has two) is to be checked; the terminal pair and $\mathcal D^a$ are no
longer intersected with $\mathcal X$; the conference examples are paragraphs of 8.1.1, no longer
example environments; the author block is the one of v1.

Second pass on 2026-11-27 (define before use, one rule for definitions: a notion that appears in a
statement gets a definition environment). Section 2 has two levels: 2.1 transition systems (pre-image,
internal behaviours and deterministic systems removed, unused), 2.2 languages and graphs, purely
formal (`def:language`, `def:graph`, `ass:dead-end`, `lem:konig` on infinite words), 2.3 switched
systems (admissibility inside `def:constrained-system`, `def:stability`), 2.4 graph-based Lyapunov
functions (PCLF and iCLF as paragraphs), 2.5 polyhedral GLFs (`def:polyhedral`,
`def:conic-partition`). Section 3 defines $\mathcal T(\mathcal L)$ and the two sets for any language;
the problems are the instances $\mathcal L_c$. Section 4 opens with the working set and the terminal
structure (moved from HSCC 6.1), with one invariance proposition for every level, so that no
statement assumes that $\mathcal D^a$ is forward invariant; 4.3 defines the answered sets once
(`eq:answered-sets`), and the corollaries are the inclusions. Section 6 has no chain table and one
name per set. Then Section 4 was reordered: 4.1 gives the definitions ($\mathcal P^a_\Gamma$,
$\mathcal X^a$, $\mathcal D_1$, $\mathcal D_2$, $\mathcal D^a$), the two facts (invariance, terminal
pair) and $\mathcal T^a$; 4.2 relates $\mathcal T^c$ and $\mathcal T^a$; 4.3 is unchanged. The
arbitrary-switching statements `prop:D1D2-invariance` and the iCLF bracket (`rem:iclf-terminal`),
used by no proof, moved to 8.1.1. Statements hold only the formal content; readings follow them.
Last structural pass: Section 4 has no heading before its first subsection (4.1 relations, 4.2
soundness and exactness); Section 8 is three levels deep (8.1.1 comparison with a common Lyapunov
function, 8.1.2 rotation family, 8.1.3 dwell time, 8.2 unstable), with no citation or raw math in a
heading; Figure 1 follows the De Bruijn paragraph; Section 5 takes the level $\Gamma=\gamma^N\tau_{\mathcal X}$.
Formulation pass on 2026-11-28: every statement fixes its data (the graph and $\mathcal A$ in
`thm:glf-stability`, `cor:glf-constrained`, `rem:glf-converse`; $\gamma$ and the $L_s$ in the
opening of `cor:generalized-pclf`; the graph in `def:graph`); `lem:words` defines $k_a$ as a minimum
and states that it is finite; `def:stability` has no $\forall$ in prose; Problem 1 says that the
observation sequence lies in $\varphi$. Same day: `cor:approximations` is a three-row display
(computed set on the left, $\subseteq$ inner, $\supseteq$ outer); item (d) of
`thm:lifted-embedding-relations` (HSCC Theorem 5.3(ii)) is now `prop:graph-language` in 4.2, in set
form, which replaces the equation `eq:answered-sets`; `lem:words`, used only by its proof, moved with
it. 4.1 holds the relations with $\pi_D$ hidden, 4.2 the sets with $\pi_D$ observed.
Redundancy pass, same day (17 pages): admissibility is defined with languages (`def:language`), so
`lem:konig` is stated for admissible words and its restatements are gone; observation sequences are
no longer called words; the claim that the construction never uses $\mathcal L_c$ opens Section 4;
the lead of Section 2 lists its content; Section 3 relates `def:embedding-ts` to [gol2014finite] in
one place; Section 5 drops three repeated sentences and the second display of $\mathrm{Pre}^a$,
writes $\mathcal P^{(s)}_{\tau_i}$ (no more $\mathcal P_i^{(s)}$), and cites
`prop:lifted-terminal-invariance` in two proofs; $\mathcal G_0$ is named where meant. Kept by
decision: the iCLF material and the semilinear paragraph stay in Section 2.
Then 4.2, retitled "Exactness and approximations", opens with why 4.1 is not enough ($\cong_B$ fails
with $\pi_D$ observed), defines $\mathcal X^\exists_{\mathcal G}$ and $\mathcal X^\forall_{\mathcal G}$
as the counterparts of the sets of Section 3 (both with $B^{\mathrm{ext}}_\omega$), then Lemma
`lem:words`, `prop:graph-language`, a transition, `cor:approximations`; the monotonicity lemma is
folded into the proof of the corollary, its only use.
Order pass, same day: Section 2 is 2.1 languages and graphs, 2.2 switched systems and stability, 2.3
GLFs, 2.4 polyhedral GLFs, 2.5 transition systems (moved last, next to its first use in Section 3,
label `sec:transition-systems`); the contributions of the introduction follow the order of the paper;
5.3 is "Correctness and termination"; Section 6 cites the definitions of 4.2; Section 8 states its
organisation before the experimental setup. Considered and rejected: moving 4.1 and 4.2 into Section 6.
Reference pass, same day: references point to the precise target (equation, statement), sections only
in roadmaps; the formula class is `def:formula-class`; the sets of 4.2 and the terminal equivalences
have equation numbers; "the Lyapunov inequalities" cite `eq:pclf-decrease`. Two `\jnew{ ...}`
arguments that dropped their leading space ("setand") are fixed.
Cleaning pass, same day. Corrections: $\mathcal X_1$ is not a projection of $\mathcal X^a$; the enabling
condition of `thm:lifted-embedding-relations`(c) holds for a complete graph (not "is" completeness);
`def:lifted-embedding-ts` no longer cites $\mathcal T^c$; abstract and conclusion say "exact or inner
and outer approximations", not "synthesis, verification or both exact"; the double-blind footnote
is gone; co-safe LTL is no longer called "the specification class" next to `def:formula-class`.
Style: no clause-joining semicolon left (list separators kept), colon elaborations and
"the first ..., the second ..." parallels rewritten in the blue text.
Correctness pass, same day (18 pages, the bibliography spills). Gap closed: `lem:words` now states
that $y$ and $y^a$ satisfy the same formulas, so `prop:exact` no longer cites `prop:graph-language`
for the controller. `rem:glf-converse` with the infinity norm gives a polyhedral GLF, so the
existence claims of Section 8 hold for the construction, which needs one. The terminal proposition
may be read on any forward invariant set between $\mathcal D_1\times S$ and $\mathcal D_2\times S$, not on
any set. `rem:general-terminal-structure` needs $0\in\mathrm{int}(\mathcal D_1)$. Existence of $\Gamma$
justified by (T1); $k\ge1$ in Section 5.1. The comparison with [gol2014finite] uses the same levels
(checked in research/HSCC2027/experiment1_gol_lazar_belta.jl), and experiment 3 fixes $N=8$
(LEVELS=9 in experiment3_diverse_pieces.jl), now stated. Experimental claims of abstract,
introduction and conclusion aligned with Section 8 (the dual quotient has fewer, not simpler, cells).
Notation pass, same day (18 pages). Defined: norms, $I_n$ and $\mathcal K_\infty$ in the notation;
forward invariance of a set of states of $(\mathcal A,\mathcal L)$ (Section 2.2) and of a transition
system (Section 2.5); "forward invariant along the edges" after `prop:lifted-terminal-invariance`;
$\mathcal U$, $\mathsf F$, $\mathsf X$, the reading of a proposition on $y\in\Pi^\omega$ and good
prefixes (Section 3); the template (Section 2.4); the working sets $\mathcal X_1,\mathcal X_2$, now
`eq:working-sets`, cited by the Fig. 3 caption. Fixed: the undefined $\mathcal D$ of [gol]; the
remark after `prop:graph-language` said "any other forward invariant set", wrongly implying that
$\mathcal D_1$ is forward invariant (now $\mathcal D_1\times S$ and sets between $\mathcal D_1\times S$
and $\mathcal D_2\times S$ forward invariant for $\mathcal T^a$); generic level $\tau$ in
$\mathcal P^a_\tau$ and `prop:lifted-terminal-invariance`, since $\Gamma$ is the terminal level;
$\to_a$ in Def 4.4; "stable sublanguage of the admissible switching signals" (abstract, intro,
Section 8.2, conclusion) is now a sublanguage of the constraint over which the system is stable;
path through nodes in the proof of `thm:glf-stability`; $\psi'\to\psi$; $S_0=S$ stated in the
comparison with [gol]; Algorithm 2 takes $\mathcal A$.
OPEN: Fig. 4 uses $\sigma=221$, $\sigma_1=212$, $\sigma_2=12112$ for finite words, while $\sigma$ is an
infinite switching signal and $\sigma_k$ a letter. The legends are baked into the PNGs by
research/HSCC2027/paper_figures/paper_figures_exp1.jl (lines 157 and 167); fixing needs that script
changed and rerun (about 4 min, rewrites seven capsule figures), then the caption aligned.
Left as is: $\mathcal Q_0$ (first iterate of Algorithm 2) next to $Q_0$ (initial states of $\mathcal Q$).
Notation pass 2, same day (18 pages, clean). Generic level $\tau$ also in (3) and Section 2.3, so
$\Gamma$ is only the terminal level. Infinite words are $\sigma$ (was $u$, which also named finite
words); a single TS input is $m$ (was $\sigma$). State set of $\mathcal T^a$ is $\mathcal X^a$ (alias
$Q^a$ dropped), initial states $\mathcal X^a_0$. $\mathrm{Pre}^a$ and $\widetilde P$ replaced by
$\mathrm{Pre}_m(\mathrm{cont}(q))$; $\mathrm{Pre}_m$ defined for any set; $-\mathcal S$ and $A\mathcal S$ in the
notation. $\widehat{\mathcal T}^c$ first in every equivalence. Prop 6.1 proof uses $\subseteq\varphi$, not
$\models$. Lemma 5.2 items on $\mathrm{conc}(q')$. Transition relation of $\mathcal T(\mathcal L)$ displayed
like that of $\mathcal T^a$; long arrows in displays. Typographical: $B(\mathcal T)$ for
$B^{\mathrm{ext}}_\omega(\mathcal T)$ ("external" dropped), $\mathsf U$, $:=$ in Section 5 and the quotient,
$P_R$ as a family union, quantifiers in words, items (a)/(b), "iff" spelled out, spaced $:=$ in the
blue displays. Restriction to a level written $\mathcal T^a|_{\mathcal P^a_{\tau_i}}$. Fig. 1 caption maps
the nodes $a,b$ to the words $1,2$. Still OPEN: the $\sigma$ legends of Fig. 4.
Notation pass 3, same day. A CLF is now a function (the single piece of a PCLF on $\mathcal G_0$).
(T2) corrected: it constrains every entry into $\mathcal D_1$ ($x(k_0)\in\mathcal D_1\Rightarrow x(k)\in\mathcal D_2$,
$k_0\le k$), as its gloss and the role of $\pi_D$ need; under constrained switching a suffix of an
admissible signal need not be admissible, so the start-only form was weaker. `prop:terminal-pair`
now proves this form (path argument from time $k_0$). `eq:conc` moved to the display defining
conc/cont/node/slice. Typographical: inline relations without wide spacing, $\subseteq$ for
$\subset$, $=$ in the numerical displays of Section 8, position ranges by inequalities, De Bruijn
nodes as words $w_1\cdots w_k$, $z^\omega$ defined, "regions of interest" throughout (the term of
[gol2014finite]; "observation region" does not occur there).
Notation pass 4, same day (leanness). Removed as unused: Def "specification satisfaction" and
$\models$ (the remark after the behavioural relations now writes $B(\mathcal T_1)\subseteq\varphi$), the
names acceptance/safety set, the number of the TS tuple, $\mathcal D_1,\mathcal D_2$ in line 1 of
Algorithm 2. The Gol system (15) is now cited by the Fig. 3 caption. One phrasing for path nodes
("an infinite path of $\mathcal G$ whose node at time $k$ is $s_k$"), "terminal observation" for
$\pi_D$, and "augmented system" as the short name of $\mathcal T^a$ (introduced in Def 4.4).
Structure pass, same day (19 pages, clean; the draft before it is commit fc3158154). New:
`lem:sequences` and `cor:terminal-independence` in Section 3 (the terminal pair does not matter
under asymptotic stability, which Theorem `thm:main`(b) now states); `lem:words` cites the lemma for
formulas. Section 4: 4.1 exactness first (`prop:graph-language` became Theorem `thm:graph-language`),
4.2 relations second (`thm:lifted-embedding-relations` became Proposition `prop:relations`);
`prop:lifted-terminal-invariance` and `prop:pclf-slice-decrease` became Lemmas
`lem:augmented-sublevel` and `lem:slice-decrease`; `prop:D1D2-invariance` moved back from 8.1.1
to follow `prop:terminal-pair`; `rem:general-terminal-structure` is "Choice of the terminal pair",
through the corollary; inner and outer approximations are defined before `cor:approximations`.
Section 2.4 now holds the certificates only, and Section 5, Algorithm 2 and `thm:main` are stated for
any GLF, with the polyhedral computation in 5.4 (see Section 2 of this plan for the variants tried and
dropped). `thm:main` states the approximations in words, and a sentence after it says that
polyhedral pieces with semilinear regions make every set exact and that the LP supplies the GLF.
The size of the quotient is subsection 5.5 (see Section 2 of this plan), so the paper has eight
sections: Applications 7, Conclusion 8.
Review and cleaning pass, same day (19 pages, clean). `thm:main` is back to inclusions (it had used
"inner approximation", defined only in prose, against the rule that a notion in a statement gets a
definition), keeps the independence clause in (b), and says "obtains" rather than "computes";
`thm:bisimulation-construction` counts set operations. The independence of the terminal pair was
said nine times: now in the introduction, the framing sentence and `cor:terminal-independence`,
`rem:general-terminal-structure` (rewritten without the leftover conference clause), `thm:main`(b)
and one sentence of 7.1.1. Lemma `lem:sequences` follows the problems. Existence of polyhedral GLFs
is stated once in 2.4 (plus `rem:glf-converse`), and the opening of 2.4 points to 5.4 instead of
listing the set operations. Section 4 has three subsections (4.1 "Terminal structure and augmented
system", heading new, reversing the choice of 2026-11-27), with `prop:D1D2-invariance` closing 4.1
after the comparison with the absorbing terminal set of [gol2014finite]. The introduction ends its
summary paragraph with "Theorem 6.2 states these results". Then: "terminal observation" is named
where $\pi_D$ is introduced (Section 3), positions in the proof of `lem:sequences` are $t$ (they
clashed with the index of $\pi_i$), and 5.1 cites 4.1 for $\tau_{\mathcal X}$. Open, optional: generic
sets written $\mathcal S$ (notation, forward invariance) next to the slices $\mathcal S_i^{(s)}$; they
could be $\mathcal Y$, as in $\mathrm{Pre}_m(\mathcal Y)$. LTL and LP are spelled out at first use.
Statement pass, same day: $\mathcal A$ is fixed once in 2.2 (reverses, for $\mathcal A$ only, the rule
that every statement fixes its data; graphs are still fixed per statement); `prop:quotient-bisimulation`,
`prop:terminal-pair` and `prop:D1D2-invariance` refer to earlier hypotheses, the last one now saying
"forward invariant for $(\mathcal A,\langle M\rangle^*)$"; the observation sequence of a trajectory is
$h(x(\cdot;x_0,\sigma))$, defined after `def:embedding-ts`, which shortens Problem 1, `lem:words`
(now only the equivalence, the rest in its proof), `prop:exact` and `thm:main`(a); `lem:slice-decrease`
is one chain, `lem:refine-validity` uses $\mathrm{Pre}_m$; `rem:glf-converse` is Proposition 2.11
with a proof (no source added; a standard reference for the extremal-norm construction would help);
titles for `prop:terminal-pair` and `prop:exact`; "is" for "is said to be"; one quantifier form in
`def:stability`; $h$ defined before $h_{\mathcal L}$ in `def:embedding-ts`. Follow-up: the proof of `thm:graph-language`
writes $h(x(\cdot;x,\sigma))$ (it used $y$, no longer defined by `lem:words`), the sentence after
`prop:exact` binds $x$, and the last sentence of Section 3, which repeated the opening of Section 4,
is gone. Section 5 is now 5.1 slices, 5.2 refinement, 5.3 correctness and termination, 5.4
"Implementation" (the two optimisations, valid for any GLF, then polyhedral pieces: semilinear sets,
exactness, complexity, quadratic pieces, why not the iCLF; label `sec:polyhedral`), 5.5 size of the
quotient, last since it uses the complexity of 5.4. Usefulness check: every definition is used,
except `rem:constraint-state`, cited by nothing yet (keep it for 7.1.3, dwell time, and drop it if
that part does not use it). "Asymptotically stable" replaces "stable" in `rem:unstable`, 7.2 and the
opening of Section 7, where the theory gives asymptotic stability. GLB recovery: `thm:graph-language`
now also holds for every specification when $\mathcal D_1=\mathcal D_2$ (one node), since then
$h^a(x,s)=h(x)$; the sets of Section 3 are defined for any specification; the paragraph after
`thm:main` says that $\mathcal G=\mathcal G_0$ under arbitrary switching contains [gol2014finite] for every
co-safe formula (the specification class alone was narrower than theirs).
LTL draft (this copy, `../HSCC2027_journal_paper_v2_ltl/`, 2026-11-28): the specification layer of
HSCC is replaced (ground rule of Section 1 superseded, item 1 of Section 7 resolved). No terminal
pair, no (T1)/(T2), no $\pi_D$, no class: specifications are LTL formulas over the regions, with one
assumption (`ass:regions`: a neighbourhood of the origin meets no region). $\mathcal T^a$ observes
$h(x)$; terminal sets are internal. Removed: `def:formula-class`, `lem:sequences`,
`cor:terminal-independence`, `prop:terminal-pair`, `rem:general-terminal-structure`, `lem:words`. New:
`lem:terminal` (every behaviour of $\mathcal T^a$ is $u\pi_\emptyset^\omega$ with $|u|\le k$),
`rem:terminal-observation` (with $\mathcal D_1=\mathcal D_2$, $\pi_D$ may be observed: contains
[gol2014finite]). `thm:graph-language` holds for every specification (short proof). Section 6 uses a
DFA for $L_\varphi=\{u\mid u\pi_\emptyset^\omega\in\varphi\}$ (subset construction from a Büchi
automaton). Example (17) is written $\mathsf G\neg\pi_2\wedge\mathsf F\pi_1\wedge\mathsf G(\pi_3\to\mathsf X\neg\pi_1)$.
About 880 words shorter, 42 statements instead of 45. Adopted the same day (copy merged into this
folder and deleted). Review pass after it: the caveat on recurrence is said once (Section 3, not
`rem:unstable`), the lead sentence of 4.2 that announced the theorem is gone, the paragraph on
terminal states keeps only the definition and the inclusion, and `prop:D1D2-invariance` moved to
7.1.1, its only use, since the terminal sets are internal (now Proposition 7.1). $L_\varphi$ kept (a
named set reads better than a sentence; $\Lambda_\varphi$ if the clash with $L_s$ ever matters).
18 pages. Order check, same day: 4.1 is now "Augmented system and terminal states", in the
order working sets, `lem:augmented-sublevel`, `def:lifted-embedding-ts`, terminal structure
((7)-(9), $\mathcal D^a=\mathcal P^a_\Gamma$ forward invariant along the edges), terminal states,
`lem:terminal`; the terminal structure now sits right before its first use, since $\mathcal T^a$ no
longer depends on $\mathcal D^a$. All other sections were checked and kept. Containment of the earlier
papers, kept simple (no new statement): two sentences in the Section 3 paragraph on the terminal
observation (formulas with $\pi_D$ only in $\psi\,\mathsf U\,\pi_D$ give the same sets as with $\mathsf G\psi$
when trajectories, once in the terminal set, visit no region and eventually remain in it), and one
sentence in `rem:terminal-observation` (Algorithm 2 and Section 6 apply unchanged with $\pi_D$ on the
terminal cells). Left for later: the title (no longer
only path-complete), the abstract, and the empty parts (5.5, 7.1.2, 7.1.3, the example of 7.2, the
memory and prediction reading of 7.1.1).
The inclusion after (3) is numbered (`eq:sublevel-propagation`) and cited by the proof of
`lem:augmented-sublevel`. Removed: `rem:iclf-terminal` (the bracket
$\mathcal D_1\subseteq\mathcal D^\star\subseteq\mathcal D_2$), replaced in 8.1.1 by the statement that
both quotients give the same sets; the Gol comparison now says the sets differ "only through the
working sets". Kept apart from the proposal: the iCLF paragraph of 2.4 moved to 5.4 with the
semilinear sets instead of being merged into 2.3 (it is the polyhedral instance, about the sets the
algorithm handles); `cor:generalized-pclf` stays a Corollary (it is one of
[lazar2010infinity, Theorem IV.1]).
Choice of the graph (2026-11-29, after commit d116fadac): new Section 7, `sec:graph-choice`. In 7.1
(`sec:graph-constraint`), `def:graph-simulation` is the simulation of [PJ:19, Definition 3.1] through a
map $\mu$, with initial nodes, and a lift is a simulated graph with the same language;
`lem:graph-simulation` gives the language inclusion and the transfer $V'_{\mu(s)}$ of a GLF
([PJ:19, Theorem 3.5]). For $\mathcal L_c=\mathcal L(\mathcal G_c,S_{c,0})$, a graph that simulates
$\mathcal G_c$ gives `thm:main`(b) and one that $\mathcal G_c$ simulates gives (a); $\mathcal G_c$ is
exact and carries a polyhedral GLF when $\rho(\mathcal A,\mathcal L(\mathcal G_c))<1$; a graph that
simulates $\mathcal G_c$ is never needed, since its GLF transfers to $\mathcal G_c$; the paths of at most
$k$ edges form a lift; under arbitrary switching the lifts of $\mathcal G_0$ are the graphs of language
$\langle M\rangle^*$, and the path lift contains the De Bruijn graph. Products of graphs were considered
and not used: the simulation covers constraints given by a graph. 7.2 (`sec:graph-tradeoff`) states
the trade-off and holds `prop:D1D2-invariance`, moved from 8.1.1, and the rotation family (empty),
moved from 8.1.2. The files of Applications and Conclusion are renamed 08 and 09. Removing Section 4.3 was
proposed and withdrawn: the paper is about symbolic control, so the chain from $\mathcal T^c$ to
$\mathcal Q$ must be explicit. Instead, `cor:plant-bisimulation`, after `thm:bisimulation-construction`,
composes it with `prop:relations` (the quotient is a finite bisimulation of $\widehat{\mathcal T}^c$
under equality and the enabling condition, as in [gol2014finite, Theorem 4.1]); `rem:constraint-state`
became prose in 7.1, where it is used; the graph simulation is identified with `def:simulation` (new
label); 7.2 says that the enabling condition holds for complete graphs and fails for the dual De Bruijn
graph; the introduction says when the quotient is bisimilar to the switched system.
Relations first (2026-11-29, after commit c6f37f3e0, the user's proposal): Section 4.2 is one statement,
`thm:relations`, merging the former `thm:graph-language` and `prop:relations`, stated for the behaviours
from each initial state, $B(\mathcal T^a,x):=\bigcup_{s\in S_0}B(\mathcal T^a,(x,s))$, since the problems
are posed per state (system-level $\preceq_B$ would not give the sets): the identity with
$\mathcal L(\mathcal G,S_0)$, the three language cases, the simulation $\mathcal R$ (no hats needed) and
the bisimulation under the enabling condition (hats). `cor:plant-bisimulation` carries it to the
quotient (per-state behaviours, $\mathcal Q\preceq_S\mathcal T^c$, bisimulation), and the proof of
`prop:exact` cites it. The sets (10), the inner/outer definitions and `rem:unstable` moved to Section 6;
`cor:approximations` is absorbed by `thm:main`, which now gives both inclusions under (a) and (b).
Removed labels: `thm:graph-language`, `prop:relations`, `cor:approximations`, `sec:answered-sets`.
Clean pass (2026-11-29): `thm:main`(a) names the map $\Omega$ of Problem 1; the hatted systems restrict
the initial states to $\mathcal X$ (one domain for every relation); the generic set is $\mathcal Y$ ($\mathcal S$ is
the slices); the controller of `prop:exact` is admissible by the labels of the paths; the opening of
Section 5 no longer mentions $\mathcal D_1\subseteq\mathcal D_2$; the paragraph of 5.4 on the induced CLF is
removed, since it repeated 2.3 (reverses the earlier choice to keep it in 5.4); `prop:D1D2-invariance` is
"Memory and prediction", with the bisimulation for complete graphs; 8.1 cites `def:graph-simulation`.
Kept: the enabling condition of `thm:relations`(c) stays unnamed (no new term). Next: the front matter
(title, abstract, contributions as a list, conclusion), after the empty parts are written.
Pass 2 (2026-11-29): done as if the empty parts were written, at the user's request; the sentences
that rely on them (5.5, rotation family, dwell time, unstable example) carry a `%` comment in the
source. "Lift" kept: it is the term of the graph literature [PEDJ:16, VD_2024].
Structure pass (2026-11-29, items 1 to 7 approved): 4.1 keeps only $\Gamma$, $\mathcal D^a$ (terminal states) and
`lem:terminal`; $\mathcal D_1,\mathcal D_2$ (`Eq:Defn_D1_and_D2`) moved to the new 7.3 "Memory and prediction"
with `prop:D1D2-invariance`; (9) removed. The relation with [gol2014finite] is one remark, `rem:gol`,
after `thm:main` (algorithm, bisimulation via `cor:plant-bisimulation`, $\pi_D$, formula translation),
replacing `rem:terminal-observation`, the translation in Section 3, the closing sentence of 5.3 and half a
paragraph of Section 6. Section 2.5: no behavioural relations between systems, `prop:simulation-behaviour`
stated for related states, no forward invariance for transition systems. Section 3 roadmap removed. 7.2 =
trade-off + rotation family. 8.2 lead shortened. 5.3 retitled "Correctness, termination and transfer". The
sets (13) use $B(\mathcal T^a,x)$. Figure `fig:construction-overview` moved to the introduction as the
overview (GLF, switched system, labels Cor 5.5 and Thm 6.2).
Layout (2026-11-30): `\FloatBarrier` before the conclusion in `main.tex` (placeins was already loaded), so
the figures of Section 8 no longer land after it; Figure 1 boxes spaced (middle columns shifted right,
narrower output box and iCLF box) so that the arrow labels clear the boxes. 21 pages with the changes page.
Leftovers (2026-11-30): the 5.3 sentence on $\mathcal G_0$ removed (in `rem:gol`; the introduction cites both);
behaviours are defined from a state only ($B(\mathcal T)$ was unused); the Section 4 lead no longer repeats
the introduction on the language of the switched system. The structure is considered done; next: the
empty parts (5.5, rotation family, dwell time, unstable example, reading of 8.1.1).
Notation (2026-11-30): $x_0$ for the initial state wherever a trajectory is written (Section 3, Problem 1,
proof of `thm:relations`, `prop:exact`), as the changes page already stated; $(x,s)$ instead of $q$ in
`cor:plant-bisimulation`; $R\in P_R$ in the initial partition; $\mathcal Q:=\mathcal Q_N$ after Thm 5.4;
Section 6 refers to the definition of $B(\mathcal T^a,x)$ in 4.2 instead of repeating it.
Statements (2026-11-30): `cor:glf-constrained` merged into `thm:glf-stability` ("Stability from a GLF",
four sources); `thm:relations` stated for one $x_0$; shorter `lem:terminal`, `def:constrained-system`,
complete/co-complete graphs, simulation relations (words only); descriptive titles for Thm 2.9, Thm 2.13,
Prop 2.19, Prop 2.21; GLF notation citation in the title. Kept: the PCLF definition (user).
Statement repass (2026-11-30): `cor:plant-bisimulation` uses $x_0$ like `thm:relations`; $:=$ for $V^\star$,
$\mathcal T(\mathcal L)$, $\mathcal T^a$, $\mathcal T/_\sim$; "simulates" and "is finite" instead of "is said to"; "each $V_s$"
in `rem:glf-converse`; comma in `thm:main`; wording in `rem:gol`; $\mathcal T^a$ associated with $(\mathcal G,S_0)$
and the GLF.
Correctness check (2026-11-30): proofs re-verified. Fixed: abstract and conclusion said "under stability"
the constraint graph and its lifts are exact; false in general (A_1 = 0, A_2 = 2I, constraint a-1->b, b-2->b:
stable over L_c, no graph with language L_c carries a GLF), now "whenever they carry a GLF"; Section 3 said
inner approximations of both solutions for unstable systems (only Problem 1); 7.1 order of the GLF hypothesis
and "never needed" (now "solves no more"); `lem:graph-simulation` "adapted from" [PJ:19]; 5.4 exact in exact
arithmetic. Source of `rem:glf-converse`: [PEDJ:16, Proposition 2.2] (arXiv 1503.06984 numbering; check the
Automatica numbering), whose proof builds |x|_v = sup over paths from v of |A'_p x| with A' = A/(rho+eps).
Conference citation (2026-11-30): placeholder entry `ACDGJR:27` (all six conference authors, HSCC '27,
no pages or DOI yet; complete after the decision). The introduction has a "preliminary version" paragraph
after the contributions; `rem:gol` is "Relation with [gol2014finite, ACDGJR:27]" and states that the
translation of psi U pi_D covers the conference formulas for every path-complete graph with S_0 = S;
Section 3 and 7.1 cite it. Fig. 5 legends regenerated 2026-11-30 (`julia -g0` avoided the LLVM OOM; cached
quotients, output in the scratchpad, copied to Figures/; capsule untouched); caption and 8.1.1 say "words".
Abstract trimmed to about 240 words, without the sentences on the empty parts. Checkpoint commit 00dab980b.
Decisions for the empty parts (2026-11-30, user): (a) the experiments keep the capsule's co-safe solver with
pi_D on the terminal cells, and the setup of Section 8 says it gives the same sets (`rem:gol`); implementing
the L_phi procedure of Section 6 in Dionysos is for before the code release. E3 (forbidden pattern: mode 1
never twice) goes in 8.1.2, now "Constrained switching" (`sec:apps-constrained`), before the dwell time
(`sec:apps-dwell`, now a paragraph). Rotation family: proposition in 7.2, comparison in 8.1.1. Material:
research/HSCC2027_journal (v1 capsule): E3, E4, E5, E6, cells_per_slice; reuse code and numbers, rewrite the
text. 5.5 written (2026-11-30): `lem:cells` (two states of a node share a final cell iff they share their initial
cell and, along every edge, the final cell of their successors; hence coarsest edge-homogeneous refinement,
[gol, Remark 5.1]) and `prop:size` (p_i <= (r+1)^{sum_{j<i} e^j}, r = |I|+1, e = largest out-degree; at most
|S| p_N states; [gol, Theorem 5.1] for G_0), with the reading: N <= 1 + log(tau_X/tau_R)/log(1/gamma), memory
through |S| and e (deterministic graphs: e <= M), facets only in the cost of each cell. 7.2 written (2026-11-30), the math of v1 Section 9 rewritten for the
rotation family only (no general coset theorem): `prop:rotation` (G_M deterministic, complete, co-complete;
square pieces, 2n facets per node; every polyhedral CLF with rate alpha has >= 2Mn facets; max_s V_s is a
product of regular 4M-gons), `prop:rotation-quotients` (no region: M(N+1) and N+1 cells), `prop:rotation-cycles`
(n = M = 2: odd cycles force R_{pi/4}-invariant pieces with >= 8 facets; G_0, every De Bruijn graph and dual have
such a node, G_2 none), figure `fig:rotation` = TikZ (2026-11-30, user's request): (a) G_4 from the user's figure in
../HSCC2027_journal_paper/HSCC_27___extension, redrawn on a square; (b) the n = M = 2 pieces (the 16-gon of
M = 4 reads as a disc). Clean pass of 5.5 and 7.2 the same day: one 'exact' claim, G_M a lift of G_0,
'window' replaced by 'last or next k modes', Prop 7.5 'Parity memory', proof of lem:cells precise on slice 0,
5.5 reading split in two paragraphs. Then (user's remark) Prop 7.5 stated for every n and M as `prop:rotation-cycles`
"Cycles and facets": a node on a cycle with A_w = alpha^|w| U^j, j coprime with 4M, has a U-invariant piece with
>= 2Mn facets; G_0, De Bruijn graphs and duals have one (j = 1), G_M none. Section 2 pass the same day: 'piece'
defined in Def 2.8, 'unless given in closed form' for the LP certificates, pointer from the iCLF paragraph to
prop:rotation, two redundant sentences removed, LP paragraphs merged, stray noindent. Section 7 sharpened the
same day: intro states the three results; 7.1 "Constraint graphs and their lifts", long paragraph split; 7.2 lead
cites prop:size; Prop 7.3 = GLF on G_M + iCLF (the CLF lower bound moved into Prop 7.4 "Cycles and facets", orbit
argument proved once), Prop 7.5 = quotients, one closing paragraph (exact trade at rate alpha, memory message once);
7.3 Prop retitled "Complete and co-complete graphs", takeaway on bisimulation vs behaviours. 7.2 leaner the same
day (compared with the extension draft HSCC_27___extension): setup states the intuition (the node carries the
orientation, the piece is the cube in that orientation); Prop 7.3 (a) GLF, (b) iCLF, (c) quotients without regions
(former Prop 7.5); Prop 7.4 restricted to cycles with one letter 2 and otherwise letters 1 (A_w = alpha^l U, no
coprimality); GLF(G,A) notation in the statements. Simplified the same day for readability (user: keep the
paper easy to read): 7.2 has one proposition `prop:rotation` (a) G_M, (b) every polyhedral CLF >= 2Mn facets,
attained by max_s V_s, (c) De Bruijn graphs and duals keep a piece >= 2Mn; the cycle argument is in the proof;
the quotient-without-regions result is dropped (degenerate; one clause in the closing paragraph); 7.1: path-lift
construction replaced by one sentence citing PEDJ:16, De Bruijn graphs and duals named as lifts of G_0, the
term 'constraint state' dropped; 7.3 opening split. Then (user) the headline of 7.2 is n vs n^2: Prop 7.3 keeps
(a) GLF on G_M and (b) every polyhedral CLF >= 2Mn (direct proof from A_2 = alpha U), the De Bruijn item is dropped;
closing paragraph and Section 7 intro and contribution item say: with n/2 modes, pieces with 2n facets each
replace the single piece with at least n^2 facets (per piece, since the totals are equal). Final polish of
Section 7 the same day: no r in 7.2 (clashed with r = |I|+1 of prop:size; n/2 instead), node described once,
'with the same contraction rate' in the headline, Lemma 7.2 in GLF notation, 7.3 closing points to the lifts.
5.5 polish the same day: Prop 5.7 retitled "Number of cells", r := |P_R|, the rate enters through N ~ 1/log(1/gamma)
(tau_R dropped), facets 'enter' the complexity of each cell. Whole-paper pass the same day: abstract fixed
('inner or outer approximations when one contains the other', not 'otherwise') and given the n vs n^2 clause;
8.1.1 placeholder for the rotation family with regions (promised by 7.2; when written, the Section 8 opening
must except its closed-form pieces from the LP); typo in the proof of lem:slice-wise-bisimulation.
rem:gol leaner the same day (user: GLB is the common Lyapunov case, no overengineering): G_0 = CLF case, algorithm
and bisimulation, pi_D on the single terminal sublevel set, then the conference via psi U pi_D -> G psi; the
side generalisation, the detour through the relation after Def 3.1 and the list of results were dropped. The
precision points on GLB (user-chosen D, absorbing D, PWL extension) were deliberately not added.
5.5 states, like GLB Section V, that the bound is very conservative (combinatorial, dynamics unused), with the
8.1.1 primal/dual example: r = 1, e = 2, N = 8 gives 2^255 > 10^76 cells per node against fewer than 4000. Still for the
empty-parts phase: the graph version of GLB Theorem 5.1 (bound on
the cells per sublevel set) and of their Remark 5.1 (coarsest refinement) in 5.5.

1. Class and macros: the format of D7, `\jnew`, `jnewblock` and `\ifshowdiff`, a changes page for the
   authors, and `main.tex` split into `sections/`.
2. Sections 2 to 6 in order, as in Section 2 of this plan.
3. Sections 7 and 8: headings, the moved HSCC material, empty placeholders.
4. Introduction, abstract and conclusion: only the sentences that the extension makes false.
5. Build with pdflatex and bibtex, with no error and no undefined reference.

Not in this pass: complexity, the rotation family, new experiments, proofs beyond the generalised
HSCC proofs, the title.

## 7. After the restructuring pass

Points to improve once the restructured paper exists, noted on 2026-11-27.

1. **The specification layer.** It is the least clean part of v2. $\mathcal D_1$ is built from the
   certificate (HSCC Section 6.1), so the data of Problems 1 and 2 depend on the graph chosen by the
   method. HSCC Remark `rem:general-terminal-structure` (any pair satisfying (T1) and (T2) could
   serve) covers it formally, but it is the one place where "the plant is a language, the graph is a
   choice" does not hold exactly. Kept as decided; expect a referee comment, and revisit.
   **Largely resolved on 2026-11-28** by Corollary `cor:terminal-independence`: under asymptotic
   stability over $\mathcal L_c$, which holds in the verification and exact cases of `thm:main`, the
   solutions do not depend on the terminal pair, so the problems no longer depend on the graph
   there. They still may for an unstable plant (Section 8.2), which `rem:general-terminal-structure`
   says.
2. **The added value of the journal.** With the core theory reduced to exactness for
   $\mathcal L(\mathcal G,I)$ and monotonicity, the contribution beyond HSCC rests on the complexity
   section, the rotation family and the applications, the unstable case first. They are to be
   written, not optional.
3. **The choice of the stable sublanguage** in 8.2 stays future work (Conclusion).
4. **The introduction and the abstract.** Introduction rewritten on 2026-11-27 around the new story:
   constrained switching in the motivation, the second limitation of [gol2014finite] (stability under
   arbitrary switching), graph-based certificates beyond path-completeness, the two inclusions, and
   the contributions in the order of the paper. The abstract still has the conference text plus one
   blue sentence; revisit it with the final results (complexity, applications). **Pass 2 (2026-11-29):**
   title "Graph-Based Lyapunov Abstractions of Constrained Switched Systems" (chosen by the user over
   "Abstractions of ... from Graph-Based Lyapunov Functions": it keeps the conference pattern), abstract, introduction and conclusion
   centred on the chain of symbolic control; contributions as an itemised list in the order of the paper,
   which serves as the outline. Sentences relying on the empty parts carry a `%` comment.
5. **This plan.** Section 3 (challenges) is history now; compress it into a short list of decisions
   and reasons, so that the plan stays readable for the co-authors.
6. **Fig. 5 legends (future work, noted 2026-11-28; Fig. 4 before the structure pass).** The panels of Fig. 5 label finite switching
   sequences $\sigma=221$, $\sigma_1=212$, $\sigma_2=12112$, while $\sigma$ is an infinite switching signal
   and $\sigma_k$ a letter. Regenerate `exp1_approach2_{synthesis,verification}.png` with legends
   showing the sequences alone, from a copy of lines 78-172 of
   research/HSCC2027/paper_figures/paper_figures_exp1.jl writing outside the capsule (the
   conference capsule must keep its figures), then align the caption: "(a) Synthesised trajectory,
   with switching sequence 221. (b) Shortest (212) and longest (12112) ...". A first attempt on
   2026-11-28 ran out of memory while loading experiment 1 (LLVM OOM); retry with more free memory.
   With it, call these finite sequences words, as in Section 2, in the caption and in 7.1.1 ("the
   14 switching sequences"), which still say "switching sequences".
7. **Two senses of "complexity" (resolved 2026-11-28).** Section 2.4 defines the complexity of a
   semilinear set as its number of facets, so Section 7, about the size of the quotient, is now
   titled "Size of the Quotient", and the introduction announces it in those words. Keep
   "complexity" for facet counts when writing it.

## 8. Running example (decided 2026-11-30)

The user's design: one running example through the paper instead of all the experiments at the end.

**The example.** The dynamics, regions and formula of [GLB, Example 3.1 and eq. (17)], under the
constraint that mode 1 is never applied twice in a row (v1 capsule E3). The constraint graph G_c has
two nodes: b, "mode 1 allowed" (initial), and a, "mode 1 just applied"; it is the De Bruijn graph of
order 1 (Fig. 2b) without the self-loop labelled 1 at a. It is deterministic with one initial node, so
the quotient is bisimilar to the switched system (Section 7.1). The system is stable under arbitrary
switching, so the constraint is a property of the plant, not a condition for stability.

**What it illustrates, section by section** (one figure per stage, not per section; examples short):
1. Section 2: the language and G_c (Fig. 2d); the system (the matrices move here from Section 8); the
   polyhedral GLF on G_c from the LP, seven cones per node as in the conference, rate 0.829 against
   0.865 for the PCLF on the De Bruijn graph and 0.94 for the CLF of [GLB].
2. Section 3: the regions and the formula (both move here from Section 8); the history of T^c.
3. Section 4: the augmented system, whose node is the node of G_c; the working and terminal sets.
   New figure: regions, pieces, working and terminal sets.
4. Section 5: N = 5 slices, 1433 cells (E3); bisimulation with the switched system; Section 5.5 measures the
   bound against it (r = 4, e = 2, N = 5: 5^31 > 10^21 cells per node vs 1433), replacing the system (17) one. New figure: the two
   layers of the quotient.
5. Section 6: the exact sets (Thm 6.2(c)) and a controller that never plays 11. New figure. The De
   Bruijn graph, whose language contains L_c, gives an outer synthesis set and an inner verification set
   (Thm 6.2(b)); E3 from the empty history: exists 99.2 exact vs 104.0, forall 59.1 vs 59.0, domain 313.4.
   The message is exactness and the node of G_c as memory. NO cost comparison (corrected 2026-11-30, user):
   the De Bruijn quotient (4625 cells) answers another problem, and no CLF/iCLF baseline exists ([GLB] needs
   arbitrary switching, the iCLF a path-complete graph). The De Bruijn graph illustrates correctness only
   (Thm 6.2(b) vs (c)); at most 7.1 notes the better rate (0.829 vs 0.865). The constrained sets are shown once.
6. Section 7.1: G_c against the De Bruijn graph (which simulates it).

**Applications become variants.** 8.1 drops the constraint: the example of [GLB] recovered, PCLF vs
iCLF (existing text and figures), the primal/dual comparison (second system, conference) and the rotation
family with regions (E6). 8.2 perturbs the system, A_1 scaled by 1.2 (rho = 1.027): unstable under
arbitrary switching, stable over the same constraint, synthesis with G_c as a sublanguage (Thm 6.2(a);
E4: rate 0.894, N = 8, 16054 cells, about 20 min). The dwell time and Section 8.1.2 are dropped (E5 has
no quotient); the introduction, the contributions and Section 7.1 stop mentioning the dwell time.

**Numbers.** Every number must come from one code version before submission: the paper's timings come
from the conference code (131 s for the 4625-cell quotient), the capsule takes 14.6 s for the same one.
Re-run everything at the end (cell counts unchanged, timings new). Data: v1 capsule research/HSCC2027_journal
(results/numbers_E3..E6, cache/E3_*.jld2, E4_*.jld2); run heavy jobs with julia -g0.

**Placement (revised the same day, user):** no example in Section 2, which stays background; only G_c as
Fig. 2d. The example is posed in one piece at the end of Section 3 (ex:running: matrices, constraint, regions,
formula); the certificate (rate 0.829, seven cones) and the domain (tau_X = smallest level containing every
region, X := X_1, S_0 = {b}) open the Section 4 example (ex:running-augmented), with the bisimulation of
Thm 4.4(c); the rate comparisons (0.865, 0.94) go to Section 7.1 or 8.

**First figure (done, 2026-11-30):** Tikz/running_sets.tex, native TikZ in the paper's font (a dozen polygons),
written by the scratchpad script running_fig.jl from the v1 capsule (same LP as E3, HiGHS); the figure sits
before ex:running-augmented and ex:running cites it for the regions.

**Second figure and Section 5 (done, 2026-11-30):** Figures/running_quotient_{a,b}.png (raster, LaTeX axes in Latin
Modern) from the cached E3 quotient by the scratchpad script running_quotient_fig.jl: node a 391 cells, node b 1042,
1433 in all; ex:running-quotient after cor:plant-bisimulation; Section 5.5 measures prop:size on it.

**Section 6 (done, 2026-11-30):** fig:running-solution (Figures/running_{synthesis,verification}.png, scratchpad
running_sets_fig.jl, cells of node b: 713 of 1042 won for exists, 310 for forall; controller from node b, word 212;
8 admissible witness words 212 ... 12222, against 14 under arbitrary switching with 12112 forbidden here);
ex:running-solution at the end of Section 6, with the De Bruijn sets of E3 for Thm 6.2(b) (exists +5%, forall ~equal).

**Sections 7.1 and 8 (done, 2026-11-30):** ex:running-graphs closes 7.1 (De Bruijn simulates G_c through the
identity; its PCLF 0.865 is a GLF on G_c; the LP on G_c reaches 0.829); 8.1 "Without the constraint" (lead =
the running example without its constraint is the example of [GLB]); 8.1.2 and the dwell time removed; 8.2 "An
unstable variant" written from E4 (A_1 x 1.2, rho 1.027; G_c with S_0 = S, 16 cones, Clarabel, rate 0.894 vs bound
0.8936; X = square [-5.9,5.9]^2, tau_X containing it; N = 8, 16054 cells, 44% certified; word 12122 from
(-6.3,-3.1)); its figure is a towrite. Introduction bullet updated.

**Order of work.** Sections 2 to 7.1 and the Section 8 restructure (done); left: the 8.2 figure, the 8.1.1
memory/prediction reading, the rotation family with regions, and the re-runs. Before: then Sections 3 and 4 with the first figure, Section 5, Section 6,
Section 7.1, Section 8, and the re-runs.

**E4 domain finding (2026-11-30).** The v1 E4 took X = the square [-5.9,5.9]^2 and tau_X = the smallest level
containing it (5.78). No region lies in that square, and R_3 is not in the piece of node b at that level, so the
setup violated R_i in X subset X_1 (Section 3, Section 4.1). The variant is re-run with the running example's
rule (tau_X = smallest level containing every region = 6.0, X := X_1) by the scratchpad script
rerun_unstable_regions.jl (cache E4_regions_order3_atol4); 8.2 and its figure use these numbers.

**Titles (user, 2026-11-30):** Section 8 is "Numerical Experiments" again (the constrained case it was to hold as
"Applications" is now the running example); 8.1 "Arbitrary switching", 8.2 "An unstable switched system"; the
Section 8 introduction says 8.1 also compares on two other systems (primal/dual, rotation family).

**Initial node (user, 2026-11-30):** no initial node in Fig. 2d nor in ex:running (L_c = L(G_c), the same from b
or from both nodes); S_0 = {b} appears only in ex:running-augmented, where the bisimulation of Thm 4.4(c) needs
it (with S_0 = S the empty word reaches a, which forbids mode 1).

**Running example trimmed (2026-11-30):** constraint in one sentence (ex:running); no repeated meaning of node a,
no provenance clause, L(G_c,{b}) = L_c in notation (ex:running-augmented); hat T^a/~ (ex:running-quotient); no
"For the running example" openers; ex:running-graphs without the sentence that repeated ex:running-solution.

**No filler (user, 2026-11-30):** the De Bruijn relation of G_c is stated only in ex:running-graphs, where it is used;
removed: the finite-prefix clause of ex:running, the first sentence of the GLB paragraph of 8.1, the lower bound 0.8936
and the no-verification sentence of 8.2 (Rem 6.4 says it), the projection clause of the Fig. 3 caption.

**Unstable variant re-run done (2026-11-30):** tau_X = 6.0, X := X_1 (all regions inside), rate 0.894, N = 9,
32530 cells (build 57 min, cache E4_regions_order3_atol4_10.jld2, 333 MB), solve 8 s; start (-6.3,-3.1), word 12122.
No certified fraction (user: not needed); fig:running-unstable inserted. The probe-grid location was the bottleneck.

**Running-example figure (user, 2026-11-30):** one full-width figure fig:running in the layout of Fig. 7: (a) the
TikZ sets, (b) the 3-D quotient, (c) the 3-D cells of W^exists with the closed loop across the layers (memory);
replaces the single-column sets figure and the two-panel quotient figure; fig:running-solution unchanged. 3-D panels
by the scratchpad script running_3d_fig.jl (CairoMakie, Latin Modern OTF via kpsewhich).

**Figure consistency pass (user, 2026-11-30):** Fig. 8 (conference sets of the GLB example) removed; Fig. 4 shows the
effect of the constraint (orange = X^exists(<M>*) minus X^exists(L_c), blue = X^forall(L_c) minus X^forall(<M>*), clipped to
X) by the scratchpad script running_delta_fig.jl; legend of the planar set figures given once (Fig. 4); bare subcaptions;
3(c) white dot at x0. Still to do in this pass: restyle the conference Figs 6, 7, 9, 10 in Latin Modern with the same
palette and the terminal sets of Fig. 6(a) drawn as in Fig. 3(a).

**Conference figures restyled (2026-11-30):** Figs 6, 7, 9, 10 redrawn from research/HSCC2027/cache by the scratchpad
script restyle_conf_figs.jl (Latin Modern, alpha 0.75 for 3-D quotients, Fig. 6(a) TikZ glb_sets.tex drawn as Fig. 3(a)
with D_1, D_2 labelled, histograms as vector PDF with the conference bins and colours).

**Examples and figures used where relevant (user, 2026-11-30; no figure removed, item 5 on D_1/D_2 kept for later):**
8.1 without the PCLF matrices and the specification paragraph (one sentence on the same sets, pointing to
ex:running-solution); primal/dual reading of memory and prediction (bisimulation vs behaviours, cost decides; no claim on
cell counts, since the dual PCLF quotient has more cells than the primal one); Fig. 9 caption without the table pointer;
ex:running-quotient shorter; Fig. 5(b) cited in 7.2.

**Examples final pass (2026-11-30):** ex:running-solution (with Fig. 4) moved before rem:gol, next to thm:main and
the inner/outer terms; its last sentence split; witness words as shortest/longest; ex:running conjuncts in order;
ex:running-quotient without the layer clause; 8.1 without the X^E/X^A shorthand.

**No "plant" (user, 2026-11-30):** the undefined term is gone from the printed text (ex:running, 8.2); 8.2 no longer writes
L_c for the running example's language, since the problem of 8.2 has L_c = <M>*.

**Full cleaning check (2026-11-30):** usage scan: every theorem, lemma, proposition, corollary and remark is cited; 8.1 applies
7.3 in one sentence instead of repeating it; class-K_infty functions kappa_1, kappa_2 (alpha is the rotation factor of 7.2);
plane rotation varrho_theta (R_i are the regions).

**Precise references (2026-11-30):** five section pointers replaced by the statement or equation they mean; [GLB] locators
(Def 3.1, Example 3.1, Algorithm 2, Section VI, checked against the GLB PDF) at the first place each result is invoked.
Left for the authors: locators for [philippe2018path] (complete/co-complete imply path-complete), [PEDJ:16] (path-dependent
Lyapunov functions) and the sources of Theorem 2.11.

**Statements and terminology (2026-11-30):** thm:bisimulation-construction names ~ (used by cor:plant-bisimulation); facets of a
piece defined after def:polyhedral; lem:terminal says trajectory; one-off variants aligned with the defined terms (synthesised
trajectory, cell, terminal, working set, sublevel sets at the terminal level).

**Correctness check (2026-11-30):** proofs, running example and numbers verified; the 14-words sentence of
ex:running-solution dropped (word counts depend on the terminal set that stops the tree, CLF vs G_c); Section 3's
bisimulation with the GLB embedding now says 'without its terminal set' (their terminal states loop on themselves).
Open: construction times in 8.1 and Table 1 are from the conference code; re-run with one code version.

**Proofs (2026-11-30):** all 19 checked correct; thm:relations proof without the sentence on complete graphs (prop:D1D2-invariance
argues it); cor:generalized-pclf sketch states the hypothesis on the rows once.

**cor:generalized-pclf (2026-11-30):** headed Proof, not Proof sketch (every step is given; the outside steps are cited results).

**Narrative pass (2026-11-30):** introduction names which limitation PCLFs and graph-based functions address, and announces the
running example in the 'In this paper' paragraph; 5.3 opening mentions the transfer to the switched system.

**Figure 1 (2026-11-30):** boxes narrowed and redistributed so the edge labels no longer touch the boxes.
**Figure 1 caption:** no longer repeats the results on the edges; says that the comparison exists only under arbitrary switching.
**Floats (2026-11-30):** fuller float pages (float parameters in main.tex); Section 8's figures defined at its start, in citation
order (Fig 6, its histogram, the primal/dual figure), single-column ones with [t]; no half-empty float pages, 19 pages.
**Cleaning pass (2026-11-30):** Section 8 states its working sets, outer levels and specifications; 8.2 uses S0={b} (same set);
"only synthesis" corrected to Theorem 6.2(a); repetitions cut (node replaces history, 7.2 vs 5.5, GLFs on G0, bisimulation sentences);
template and polyhedral-CLF wording unified; GLF named in the introduction; abstract, Section 3, conclusion and Lemma 5.3 wording; the primal/dual parallel rewritten.
**Layout:** \raggedbottom, since the twocolumn option's \flushbottom spread a short column of Section 8 into gaps; the line of the two quotients' sets reworded so it no longer stretches.
**Captions (2026-11-30):** Fig 10 re-rendered on X at node b (drawn as Fig 4); Fig 4(b) second word violet; Fig 9 notes the maxima;
iCLF before PCLF in Table 1, the panels of Figs 6 and 8 and the histogram captions; Fig 5(b) names unit balls; Fig 8 subcaptions without periods.
**Terminology (2026-11-30):** one name per object (iCLF, PCLF-/iCLF-based, cell, facets, the construction, switched linear,
terminal level); Section 4 titled The Augmented System; N no longer called a number of slices. Remark 6.5 title kept (user).
**Last nits:** abstract "certify stability under constrained switching"; Section 5 opening no longer repeats the finite bisimulation; "recursively" dropped.
**Sources (2026-11-30):** locators checked against the PDFs in sources/ (untracked); Thm 2.9 adapted from the thesis Thm 5.12,
athanasopoulos2019 dropped there; LD:06 added for path-dependent LFs; proofs of classical results commented (Thm 2.9, first claim of Prop 2.10).
**Figure capsule:** research/HSCC2027_journal/figures/ regenerates every generated figure pixel-identically (FIGURES_OUT check).
**Final nits:** Theorem 2.9's adaptation sentence defines its symbols; Section 4.1 introduces the graph before the GLF; Lemma 7.2 also cites the thesis Theorem 6.6.
**Classical graph results to Section 2 (2026-11-30):** simulation of graphs (Def, adapted from the thesis Def 6.4, PJ:19 cited plainly) + language inclusion in 2.1;
GLF transfer (Lemma, adapted from the thesis Thm 6.6, proof commented) in 2.3; the transition-system reading in 2.5; Section 7.1 keeps only Def Lift.
**Loose ends of the move:** the contributions cite Lemma 2.12 for the transfer to a lift; the unused sentence reading graphs as transition systems removed.
**Rotation family (2026-11-30):** 8.1 compares both constructions without regions (Table Tab:rotation, from the capsule's E6, n in {2,4}, M in {2,3,4}, alpha 0.8, N = 4, tau_X = 1):
no cell is split, cells N+1 and M(N+1), PCLF faster in every case (1.4 to 120). The runs with regions are dropped (user); one hedge sentence stays. 7.2 ends on the trade.
**Rotation precision:** the iCLF contracts exactly too (max over permuted pieces); the terminal slice is excluded from 'onto the slice below'; Section 8 opening names the rotation family.
**Narrative links (2026-11-30):** 7.3 points to Fig 6a (D1, D2, D2 invariant on the complete De Bruijn graph) and to the primal/dual
certificates; Section 8 opening: the constrained case is the running example (Ex 4.5, 5.6, 6.3, Figs 3, 4); Ex 6.3 names the PCLF of rate 0.865;
contributions: the cells of the quotients keep the facet gap without regions. This settles the deferred D1/D2 item.
**Terminology (3):** 'regions' after the definition of the regions of interest; the contributions gloss 'lifts'; 'dead end' and the emphasis on
'quotient constructions' dropped; 'layers' only in captions. 'Kleene closure' kept: it is named where <M>* first appears (user).
**Structure (titles):** 8.1 'Comparison with the iCLF'; 4.1 'Definition and terminal states'; 4.2 'Relations with the switched system';
Section 7 opening reduced to a roadmap (the 2n vs n^2 and bisimulation statements stay in 7.2 and 7.3).
**Content order (2026-12-01):** K_infinity dropped (only in the commented proof of Thm 2.10); Def 7.1 just before the lifts of G_c;
Section 3 gathers the comparison with the terminal observation of [19] in its last paragraph; the graph-node sentence follows Def 4.2; intro avoids two 'In many'.
**Notation (5):** after (13), the sets are X^E(L(G,S0)) and X^A(L(G,S0)) by Thm 4.4; varrho_theta dropped from 7.2 (read as rho).
Trajectories of Figs 4 and 10 at 2 pt (capsule fig_running_solution.jl, fig_unstable.jl).
**Section 8 roadmap:** 8.1 compares with [19] on the iCLF, as its title says.
**Numbers from the capsule (2026-12-01):** the paper inputs numbers/E1..E5 (macros) and the rows of Tables 1 and 2,
written by research/HSCC2027_journal; rates rounded up (0.829 -> 0.830, 0.894 -> 0.895, 0.903 kept); Section 8 states the timing protocol.
**One main.tex (2026-12-01):** sections 01 to 09 inlined into main.tex and 00 into changes.tex, sections/ deleted, for Overleaf (user);
Tikz/ and numbers/ (macros, table rows) stay separate files.
**Timed re-run (2026-12-01):** the capsule re-ran everything from an empty cache with timing; every count, rate, word and figure is
unchanged (15 figures identical). The times are the medians of the protocol: Gol et al. 18.3 s and 43.5 s (were 131 and 256),
Table 1 8.68/2.64/14.4/9.53 s (were 13.9/4.6/31.8/14.1), Table 2 speed-ups 1.4 to 284 (were 1.4 to 120). The PCLF-based
construction is now 3.3 times faster on the primal certificate and 1.5 on the dual one, so 8.1 says 'faster' without a factor (user).
**Style pass (2026-12-01, user: 'does not sound AI written'):** fixes: '.}.' after the notation, 'exactly when' in the abstract
(-> 'without approximation when'), 'amenable to', 'solved in exact arithmetic', acknowledgments (No.~101177842 (Unimaas), project
SIDDARTA, an FNRS). 'so that' 45 -> 16 (proofs and purpose kept); 'exact' defined next to inner/outer approximation and used for that
sense only, 'computed in exact arithmetic' for the other, 'solves both problems exactly' -> 'gives exact solutions'; the money
metaphors (paid, buy, price, trade, charged) stated literally, 'trade-off' kept once in the abstract; intensifiers and fillers
(significantly, substantially, considerably, very, briefly, explicitly, directly) and stock moves ('Rather than', 'This is
restrictive:', 'makes these sets usable', trailing -ing clauses) removed; the conclusion's last sentence split.
**Second check (2026-12-01):** 'at least M times fewer' (7.2 lead-in) and 'against at least n^2' (after Prop 7.3); stacked 'which'
clauses rewritten after Lemma 2.12, in 2.3 (iCLF family sentence), in the introduction and in the setup of Section 8; the repeated
'more nodes allow simpler pieces' in 7.2 replaced by the cost of the additional nodes. Open: 'appeared in [ACDGJR:27]' and its bib
entry, after the HSCC'27 decision.
**Notation (6, 2026-12-01):** the largest out-degree of Prop 5.8 is Delta (was e, also the index of the cone generators); the cones of
Def 2.16 are 'the convex cones generated by' the points (r(x) and Conv dropped, r stays |P_R|); 'augmented state space' -> X^a; the
pointer to Prop 7.3 moved from 2.3 to 2.4, after the definition of facets; rho(A) dropped for rho(A,<M>*). Kept: the subscript of
the simulation relations, L_phi, 2piZ. The capsule's E1 writes \ERunBoundDelta.
**Narrative pass (2026-12-01):** thesis 'the graph plays two independent roles' (its language decides what the bisimulation answers,
its memory acts on the complexity of the pieces, lifts change only the memory) in the abstract (276 -> 250 words), the introduction
(split in two paragraphs, one per role, with the mechanism: each inequality involves the two pieces of an edge, no piece decreases
under every mode) and the conclusion; the contributions open with the main one (Sections 4 to 6); Section 5.4 states the inset of
the implementation (10^-3, 10^-4 in 8.2: thin uncovered strips, certified by neither set) and 8.1 says 'up to the strips'; Ex 6.3
says that an abstraction ignoring the constraint certifies the orange states with forbidden controllers. Now 20 pages (the
references spill onto page 20). Open: synthesis times on the quotients (capsule), the 'and and' author of [Donkers11].
**Planned (2026-12-01):** synthesis/verification times on the quotients and a lift of G_c; see the capsule's plan.md, section 13. Bib: doubled 'and' removed (Donkers11, ZHANG201342). Intro: memory that records versus predicts (Section 7.3) added to the memory paragraph.
**Implementation details (2026-12-01, user: not too much numerical or code detail):** the three-sentence inset paragraph of 5.4 became one sentence after 'solved in exact arithmetic' (floating point, cutting hyperplanes moved inward by at most 10^-3, the sets of Prop 6.1 slightly smaller than in exact arithmetic); the timing protocol and the co-safe form moved into the code footnote of Section 8; 'Up to the strips' removed from 8.1. Back to 19 pages.
**Third clean check (2026-12-01):** abstract: 'this' -> 'exploiting its structure', 'then' and 'finite' dropped (250 words); intro memory paragraph: topic sentence covers Section 7.3, 'quotient' -> 'abstraction'; conclusion: the graph's language decides through the inclusions (it does not 'enter only through' them); the fixed-point sentence of Section 6 split. 20 pages again (references spill).
