## 0.2.0a1 — Sprint 2 (2026-11-18)

- Congelada a seleção de 35 rotações, SHA-256 reprodutível e menor modular não nulo em F11/F101.
- Implementada eliminação exata em Q(√5), inversão e verificação das 6.000 coordenadas.
- Implementado limite rigoroso de κ₀ < 63 por frame do A5 e intervalos racionais.
- Comparadas seleção greedy exata/modular e seleção RRQR congelada; registrados diagnósticos de condicionamento.
- Incluído verificador separado que valida o certificado serializado sem chamar a geração da inversa.
- Esclarecidos ângulo espacial SO(3), PTM apenas qubit, orçamento de consultas da dilatação Stinespring conhecida.
- Nenhum solver QC-CC implementado; limites e pendências herdadas preservados.

# Changelog

## 0.1.0a1 — Sprint 1, núcleo científico de canais

- PTM/Bloch para qubits, inclusive canais não unitais, transformações de estados e rotação SU(2) eixo–ângulo.
- Operadores rotulados, permutações e traços parciais explícitos.
- Simulação exata do quantum switch com um canal conhecido via dilatação de Stinespring controlada; caso de dois desconhecidos permanece aberto.
- API para supercanal serial CPTP e conversões Choi/Kraus nomeadas.
- Referência analítica para distância diamante e estimador CVXPY opcional, sempre não certificado.
- Novos testes de limites, fase global, Kraus gauge, referência/qutrit e erros de dimensão.
- Sprint 0: verificação explícita de coprimalidade modular e reclassificação de multilinearidade QC-CC como PARCIAL.
- Fixture JSON para a futura V2 (Bloch); sem introduzir interface WebGL.
- Sem mudança nas convenções matemáticas v0.2.1; nenhum QC-CC SDP executado.

## 0.0.1 — Sprint 0, protótipo inicial

- 60 rotações icosaédricas exatas, posto 35 certificado modularmente, Choi e switch de referência, 39 testes.
