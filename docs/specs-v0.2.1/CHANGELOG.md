# Changelog — Quantum Causality Lab

## 0.2.1 (18/11/2026) — revisão do parecer DeepSeek sobre v0.2

- Incluído `05-QC-CC-FORMULATION.md` com contrato de 4 slots, equações numeradas (QC-01 a QC-10), dual por histórico e bloqueios explícitos. A **transcrição integral da Proposição 5 de Wechs ainda é P0 pendente**, não foi falsamente rotulada como pronta.
- Sprint 0 passa a incluir enumeração de 60 rotações do grupo icosaédrico e posto 35 em protótipo exato, antes de definir fallback; seleção definitiva das 35 e hash na Sprint 2.
- Manifesto agora exige lista ordenada de rotações da base e SHA-256 da seleção, sem valores inventados até produção dos artefatos.
- Marco visual V2 isolado após Sprint 1; primeira entrega V2+V3 após Sprint 2.
- QC-CC: detalhadas as folgas PSD por histórico, os multiplicadores das igualdades e a verificação de margem.
- Explicitada distinção entre os 19 prefixos de **tipos de canal** e 65 prefixos de **slots etiquetados**, nenhuma contagem equivale por si só aos blocos de SDP.
- **Correção matemática ao parecer:** para a mesma seleção de rotações e todo \(\eta<1\), as coordenadas algébricas de reconstrução e \(\kappa_\eta\) são invariantes com \(\eta\), apesar do possível aumento do condicionamento numérico quando \(\eta\to1\). Testes em 0.5/0.9/0.99 passam a ser diagnósticos numéricos, não provas de divergência de \(\kappa\).
- Mantida a necessidade de benchmarks reais para memória e desempenho antes de jobs FO/QC-CC completos.

---

# Changelog — Quantum Causality Lab

## 0.2.0 — 2026-11-18

### P0 corrigidos na especificação

- Criado `MATHEMATICAL-CONVENTIONS.md`, com Choi não normalizada e entrada primeiro, fórmula de *link product* por transposição parcial, forma por índices e mapeamento de slots externos/internos.
- Substituída a afirmação/teste de linearidade em `J_A`/`J_B` por **multilinearidade nos quatro slots independentes** antes da repetição da mesma caixa-preta.
- Corrigido o dimensionamento do SDP de quatro slots: 256 é dimensão Hilbert dos 8 fatores; 65.536 é o número de **entradas da matriz** 256×256. Com controle+alvo externos, 4096×4096, sem reduções.
- Esclarecido que a base 35×35 dá garantia direta de igualdade universal **exata**. Adicionada extensão condicional para erro aproximado com fatores `kappa`, que exigem cotas verificáveis.
- Formalizado fallback de condicionamento com escalonamento por setores, base alternativa, precisão elevada e critérios por resíduos, sem limiar universal arbitrário.
- Documentado que a convenção formal está **definida**, mas a equivalência completa ao baseline e QC-CC multi-slot seguem pendentes de testes.

### P1 incorporados

- Tabela conceitual de cones primal/dual e certificado de inviabilidade para FO/MIX/QC-CC; projeção de testemunhas em setores como exploração.
- Direção das implicações de viabilidade e inviabilidade da hierarquia FO → MIX → QC-CC.
- Dependência dos pesos MIX nos parâmetros conhecidos de ruído, sem acesso às unitárias desconhecidas.
- Etiquetas `A1/A2`, `B1/B2` com duas consultas à **mesma** caixa-preta por tipo.
- Correção de equivalente físico da troca de ramos A↔B com X no controle.
- Clarabel como candidato adicional a SCS e MOSEK.
- V3 com estrutura de grupo/geradores; V7 com **faixa admissível**, não erro ótimo inferido.
- Checklist de prontidão de Sprint 0 e registro auditável de evidências por item.

### Correções adicionais ao parecer do DeepSeek

- **Linearidade:** uma estratégia com consultas repetidas é linear em cada slot independente, mas pode ser quadrática no canal depois da identificação; o teste do parecer, aplicado à diagonal, teria produzido falso negativo.
- **Dimensão:** `2^16=65.536` é contagem de entradas de uma matriz 256×256, não a dimensão Hilbert de uma matriz 65.536×65.536.
- **Exemplos do baseline:** repos contém exemplos com entrada fixa e/ou alvo descartado, que não comprovam diretamente QCS-01 preservando controle+alvo.
- **Exatidão algébrica:** usar `Q(sqrt(5))` em PTM real e extensão `Q(sqrt(5),i)` para Choi computacional, quando necessária.

### Não alterado

- Objetivo científico QCS-01 e orçamento (2,2).
- Dimensão 35 para duas consultas à família ruidosa, contorno de erro nulo e limites superiores conhecidos.
- Regras de certificar matematicamente resultados antes de apresentá-los como prova.

## 0.1.0 — 2026-11-18

- Primeira especificação científica, de engenharia e de visualização 3D após o terceiro debate.
