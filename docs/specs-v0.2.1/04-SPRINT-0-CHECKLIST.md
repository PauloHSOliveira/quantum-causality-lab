# Quantum Causality Lab — Checklist de prontidão da Sprint 0

**ID:** QCL-READY-001  
**Versão:** 0.2.1  
**Data:** 18/11/2026  
**Estado:** planejamento; **nenhum item técnico de execução foi declarado concluído**.

## 1. Objetivo e critério de saída

A Sprint 0 não procura decidir QCS-01, nem gerar uma visualização 3D, nem executar o SDP completo. Ela fecha **convenções matemáticas**, define as **fronteiras entre modelos**, entrega **fixtures independentes** e avalia **capacidade computacional**. A transição para Sprint 1 requer completar todos os itens P0 abaixo, armazenar suas evidências e fazer revisão cruzada.

## 2. Bloqueios P0 (12 itens; numeração histórica preservada)

| ID | Tarefa verificável | Evidência exigida | Situação |
|---|---|---|---|
| S0-P0-01 | Implementar Choi não normalizada e ordem `in⊗out`, aplicar canal a densidade | Fixture identidade, X, Z, Hadamard, D, traço parcial e CPTP | Pendente |
| S0-P0-02 | Implementar composição direta por índices e *link product* com rótulos | Igualdade bit a bit/exata quando racional e tolerância declarada em casos complexos; comparação com referência acadêmica em seu escopo | Pendente |
| S0-P0-03 | Registrar slots físicos `A1,A2,B1,B2`, identificados por canal | Manifesto e teste de `A1=A2`, `B1=B2` após teste multilinear por slot | Pendente |
| S0-P0-04 | Verificar multilinearidade no **slot independente** para FO, MIX e protótipo QC-CC | Testes com combinações assinadas por slot + teste que detecta quadraticidade após identificação | Pendente |
| S0-P0-05 | Transcrever relações de causalidade de um comb FO e QC-CC (com equações/páginas) | Documento de mapeamento para Wechs e instâncias pequenas; sem extrapolar QC-QC | Pendente |
| S0-P0-06 | Inventariar dimensões de operadores e blocos PSD de FO/MIX/QC-CC | Tabela por bloco, cardinalidade, equações e estimativa de memória; benchmark reduzido | Pendente |
| S0-P0-07 | Definir dual concretamente e validar um certificado de inviabilidade numa fixture conhecida | Dados `A`, `b`, `K`, `y`, checagem `A*(y)∈K*`, margem estrita com limites de erro | Pendente |
| S0-P0-08 | Definir fallback de condicionamento **após S0-P0-11** | Política por resíduos/precisão, protótipo base bruta vs setorial; distinguir \(\kappa\) algébrico invariável de mau condicionamento numérico | Pendente |
| S0-P0-11 | Gerar 60 rotações exatas do icosaedro e verificar posto 35 no protótipo | Enumeração \(A_5\), fechamento/inversos, posto exato 35 em representação de Pauli; **não** exige seleção mínima final | Pendente |
| S0-P0-12 | Documentar forma por históricos e bloqueios QC-CC em `05-QC-CC-FORMULATION.md` | Equações numeradas, correspondência à Proposição 5, slots etiquetados, fixture de normalização; transcrição completa P0 antes de qualquer SDP QC-CC | Pendente |
| S0-P0-09 | Comparar convenções/documentação com baseline de Bavaresco/Quintino | Matriz de equivalência de interfaces, transposições, dimensões e restrições; divergências rastreadas | Pendente |
| S0-P0-10 | Verificar GPL-3.0, atribuição e regra de não incorporar código sem avaliação | Registro de decisão de licenciamento e pinagem de referências | Pendente |

**Observação:** a escrita da convenção em `MATHEMATICAL-CONVENTIONS.md` encerra a **escolha formal**, mas não encerra a **verificação do mapeamento para implementações externas**, que permanece P0.

**Ordem obrigatória:** `S0-P0-11` → `S0-P0-08`; `S0-P0-12` fecha os bloqueios formais antes de implementar QC-CC. A seleção final de 35 índices e seu SHA-256 serão concluídos na Sprint 2, não retroativamente atribuídos a Sprint 0.

## 3. Melhorias P1, não bloqueantes para o primeiro núcleo

| ID | Melhoria | Aceite |
|---|---|---|
| S0-P1-01 | Comparar Clarabel, SCS e MOSEK quando houver fixtures reproduzíveis | Benchmark versionado por instância |
| S0-P1-02 | Tabela de cones duais FO/MIX/QC-CC no formato efetivamente usado no solver | Sem abreviar restrições por históricos |
| S0-P1-03 | Base algébrica alternativa/ortogonalização por setores de Wigner | Posto exato preservado, condição medida |
| S0-P1-04 | Documentar equivalência A↔B e X no controle no switch | Teste para entradas em superposição e referência emaranhada |
| S0-P1-05 | Planejar V3 com grafo de geradores/tabela de grupo e V7 como faixa admissível | Critérios VIS-10/11 incorporados |
| S0-P1-06 | Planejar projeção de testemunha em setores como exploração | Projeção só certificada se cone dual reverificado |
| S0-P1-07 | Estimar numericamente condicionamento em \(\eta=0.5,0.9,0.99\) e comparar coordenadas algébricas | Teste de regressão com base da Sprint 2; \(\kappa_\eta=\kappa_0\) analiticamente, medir resíduos em vez de supor divergência |

## 4. Modelo de registro de evidência por item

Cada item deverá armazenar:

```yaml
id: S0-P0-02
status: PENDING # PENDING | VERIFIED | FAILED | BLOCKED
reviewer: TBD
conventions_id: QCL-MATH-001/v0.2.1
reference_commit: TBD
fixture_id: TBD
run_hash: TBD
independent_check: TBD
precision: TBD
notes: TBD
```

Nenhum item muda para `VERIFIED` com base apenas em um print, log ou status de solver; precisa de fixture reproduzível e condição de aceite explícita.

## 5. DoD da Sprint 0

- [ ] `MATHEMATICAL-CONVENTIONS.md` mapeado para implementações e fixtures, sem ambiguidades de eixo.
- [ ] `link_product` testado contra composição direta e instâncias de referência.
- [ ] Quatro slots independentes e identificação de caixas-pretas repetidas testados.
- [ ] Histórico QC-CC e normalizações especificados com números de equação e verificações locais.
- [ ] Inventário dimensional FO/MIX/QC-CC com memória estimada e piloto reduzido concluído.
- [ ] Validador de cone dual demonstrado em instância pequena.
- [ ] 60 rotações exatas geradas em protótipo e posto 35 demonstrado por cálculo exato (`S0-P0-11`).
- [ ] Condicionamento/fallback de base documentados e comparados numericamente sobre o protótipo (`S0-P0-08`); a seleção mínima final fica na Sprint 2.
- [ ] Documento QC-CC por históricos mapeado às equações da Proposição 5 e fixtures de normalização (`S0-P0-12`).
- [ ] Códigos acadêmicos citados com versão e decisão de licença.
- [ ] Revisão independente registrada.

**Próxima entrega permitida:** Sprint 1 — núcleo de canais; em paralelo, seleção definitiva de base e hashes na Sprint 2. V2 isolada depende da Sprint 1; V2+V3 depende da Sprint 2. **SDP completo QC-CC não está liberado apenas com esta documentação.**
