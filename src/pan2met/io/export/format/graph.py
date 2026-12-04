"""
Write the metabolic network as a graph.*


The supported graph file format corresponds to the graph file format supported by graph-tool: they includes the binary gt file format, graphml, dot, gml, gexf, pajek, cytoscape_json, etc. See https://graph-tool.skewed.de/static/docs/stable/autosummary/graph_tool.Graph.html#graph_tool.Graph.save for details.
"""

import argparse

import graph_tool as gt

from ....config import default_config, override_config
from ....io.knowledge_base import KnowledgeBase, select_kb
from ....utils import read_list


def get_reaction_vertex(graph: gt.Graph, reaction: str) -> gt.Vertex:
    if reaction not in graph.gp["reaction_to_vertex"]:
        vertex = graph.add_vertex()
        graph.vp["label"][vertex] = reaction
        graph.gp["reaction_to_vertex"][reaction] = vertex
        return vertex
    else:
        return graph.gp["reaction_to_vertex"][reaction]


def get_metabolite_vertex(graph: gt.Graph, metabolite: str) -> gt.Vertex:
    if metabolite not in graph.gp["metabolite_to_vertex"]:
        vertex = graph.add_vertex()
        graph.vp["label"][vertex] = metabolite
        graph.gp["metabolite_to_vertex"][metabolite] = vertex
        return vertex
    else:
        return graph.gp["metabolite_to_vertex"][metabolite]


def to_reaction_graph(
    pathways: list[str],
    kb: KnowledgeBase,
    assigned_reactions: set[str] | None = None,
    putative_reactions: set[str] | None = None,
    spontaneous_reactions: set[str] | None = None,
) -> gt.Graph:
    """
    Generate a directed reaction graph, annotated with the state of the reaction (either 'assigned', 'putative' or, 'spontaneous', or 'hole')
    """
    reaction_graph = gt.Graph(directed=True)
    reaction_graph.vp["label"] = reaction_graph.new_vertex_property("string")
    reaction_graph.vp["spontaneous"] = reaction_graph.new_vertex_property("bool")
    reaction_graph.vp["class"] = reaction_graph.new_vertex_property("string")
    reaction_graph.gp["reaction_to_vertex"] = reaction_graph.new_graph_property(
        "python::object"
    )
    reaction_graph.gp["reaction_to_vertex"] = {}

    if assigned_reactions is not None and putative_reactions is not None:
        assert len(assigned_reactions.intersection(putative_reactions)) == 0, (
            "assigned and putative reaction sets should be disjoint."
        )

    def annotate_reaction_vertex(vertex, reaction):
        if assigned_reactions is None and putative_reactions is None:
            reaction_graph.vp["class"][vertex] = "undefined"
        elif assigned_reactions is not None and reaction in assigned_reactions:
            reaction_graph.vp["class"][vertex] = "assigned"
        elif putative_reactions is not None and reaction in putative_reactions:
            reaction_graph.vp["class"][vertex] = "putative"
        else:
            reaction_graph.vp["class"][vertex] = "hole"

        if spontaneous_reactions is not None:
            if reaction in spontaneous_reactions:
                reaction_graph.vp["spontaneous"][vertex] = True
            else:
                reaction_graph.vp["spontaneous"][vertex] = False

    for pathway in pathways:
        for reaction1, reaction2 in kb.pathway_reaction_order(pathway):
            reaction1_vertex = get_reaction_vertex(reaction_graph, reaction1)
            reaction2_vertex = get_reaction_vertex(reaction_graph, reaction2)
            annotate_reaction_vertex(reaction1_vertex, reaction1)
            annotate_reaction_vertex(reaction2_vertex, reaction2)

        _edge = reaction_graph.add_edge(reaction1_vertex, reaction2_vertex)

    return reaction_graph


def to_bipartite_graph(
    pathways: list[str],
    kb: KnowledgeBase,
    assigned_reactions: set[str] | None = None,
    putative_reactions: set[str] | None = None,
    spontaneous_reactions: set[str] | None = None,
) -> gt.Graph:
    """
    Generate a directed bipartite graph, with
    """
    metabolite_graph = gt.Graph(directed=True)
    metabolite_graph.vp["label"] = metabolite_graph.new_vertex_property("string")
    metabolite_graph.vp["spontaneous"] = metabolite_graph.new_vertex_property("bool")
    metabolite_graph.vp["class"] = metabolite_graph.new_vertex_property("string")
    metabolite_graph.vp["type"] = metabolite_graph.new_vertex_property("string")
    metabolite_graph.gp["reaction_to_vertex"] = metabolite_graph.new_graph_property(
        "python::object"
    )
    metabolite_graph.gp["reaction_to_vertex"] = {}
    metabolite_graph.gp["metabolite_to_vertex"] = metabolite_graph.new_graph_property(
        "python::object"
    )
    metabolite_graph.gp["metabolite_to_vertex"] = {}

    if assigned_reactions is not None and putative_reactions is not None:
        assert len(assigned_reactions.intersection(putative_reactions)) == 0, (
            "assigned and putative reaction sets should be disjoint."
        )

    def annotate_metabolite_vertex(vertex, metabolite):
        metabolite_graph.vp["label"][vertex] = metabolite
        metabolite_graph.vp["type"][vertex] = "metabolite"

    def annotate_reaction_vertex(vertex, reaction):
        metabolite_graph.vp["label"][vertex] = reaction
        metabolite_graph.vp["type"][vertex] = "reaction"
        if assigned_reactions is None and putative_reactions is None:
            metabolite_graph.vp["class"][vertex] = "undefined"
        elif assigned_reactions is not None and reaction in assigned_reactions:
            metabolite_graph.vp["class"][vertex] = "assigned"
        elif putative_reactions is not None and reaction in putative_reactions:
            metabolite_graph.vp["class"][vertex] = "putative"
        else:
            metabolite_graph.vp["class"][vertex] = "hole"

        if spontaneous_reactions is not None:
            if reaction in spontaneous_reactions:
                metabolite_graph.vp["spontaneous"][vertex] = True
            else:
                metabolite_graph.vp["spontaneous"][vertex] = False

    for pathway in pathways:
        for reaction in kb.reactions_of_pathway(pathway):
            reaction_vertex = get_reaction_vertex(metabolite_graph, reaction)
            annotate_reaction_vertex(reaction_vertex, reaction)
            reactants, products = kb.sides_of_reaction(reaction, coefficient=False)
            for reactant in reactants:
                reactant = str(reactant)
                reactant_vertex = get_metabolite_vertex(metabolite_graph, reactant)
                annotate_metabolite_vertex(reactant_vertex, reactant)
                _edge = metabolite_graph.add_edge(reactant_vertex, reaction_vertex)
            for product in products:
                product = str(product)
                product_vertex = get_metabolite_vertex(metabolite_graph, product)
                annotate_metabolite_vertex(product_vertex, product)
                _edge = metabolite_graph.add_edge(reaction_vertex, product_vertex)

    return metabolite_graph


def argument_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-p", "--pathways", help="input file path listing pathways", required=True
    )
    parser.add_argument(
        "-o", "--output", help="output file path for the graph", required=True
    )
    parser.add_argument(
        "-c", "--config", help="path to an output file path", required=True
    )
    parser.add_argument(
        "--type",
        choices=["reaction", "bipartite"],
        help="type of graph to generate",
        required=True,
    )
    return parser


def main():
    parser = argument_parser()
    args = parser.parse_args()

    if args.config:
        config = override_config(args.config, default_config)
    else:
        config = default_config

    kb = select_kb(config)
    pathways = read_list(args.pathways)
    if args.type == "bipartite":
        graph = to_bipartite_graph(pathways, kb)
    elif args.type == "reaction":
        graph = to_reaction_graph(pathways, kb)
    else:
        raise ValueError(
            "--type argument is invalid. expected one of {'bipartite', 'reaction'}"
        )

    for item in frozenset(graph.gp.keys()):
        del graph.gp[item]
    graph.save(args.output)


if __name__ == "__main__":
    main()
