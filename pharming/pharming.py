
# Created by: L.L. Weber
# Created on: 2024-02-29 18:40:59
import os
import pickle
from pathlib import Path
import itertools
import networkx as nx 
import numpy as np
import multiprocessing
import sys
import time
from .sti_v2 import STI
from . import clonelib
from .tree_merging import ClonalTreeMerging
from .utils import concat_and_sort, timeit_decorator, get_top_n
from .dcf_clustering_torch import DCF_Clustering
from .threshold_analysis import analyze_coclustering_thresholds, filter_stable_snvs


class Pharming:
    def __init__(self, 
                dcfs=None, 
                k=3,
                start_state=(1,1), 
                seed=102,
                verbose=False, 
                top_n=3, 
                collapse=False,
                order = "weighted-random",
                ninit_segs = None,
                ninit_Tm = None,
                cell_threshold=5,
                thresh_prop = 0,
                sum_condition = True
                  ) -> None:
        
        
        self.verbose =verbose
        self.verbose = True 
        self.rng = np.random.default_rng(seed)

        if dcfs is not None:
            self.k = len(dcfs)
            self.delta  = dcfs 
        else:
            self.k = k 
            self.delta = None
        
 

      
        self.cnatrees = {} 


        
        self.start_state = start_state
        print(f"Start state: {self.start_state}")
        self.ninit_segs= ninit_segs
        print(f"Max # of initial segments: {self.ninit_segs}")
        self.ninit_Tm = ninit_Tm
        print(f"Max # of full inference mutation cluster trees {self.ninit_Tm}")
        self.top_n = top_n
        print(f"Top n: {self.top_n}")

        self.collapse = collapse
        if cell_threshold is not None:
            self.cell_threshold = cell_threshold
        else:
            cell_threshold = 0

        print(f"Collapse CNA internal nodes: {self.collapse} with cell threshold: {self.cell_threshold}")
        self.order = order
        print(f"Integration ordering: {self.order}")
      
        self.thresh_prop = thresh_prop
        print(f"CN states threshold proportion of cells per segment: {self.thresh_prop}")
        self.sum_condition = sum_condition
        print(f"Filtering mutation cluster trees using the sum condition: {self.sum_condition}")

                
     
    @staticmethod
    def check_dcfs(T, delta):
   
        for u in T:
            desc_dcf = sum( delta[u] for u in  sorted(T.successors(u)))
            if delta[u] < desc_dcf or desc_dcf > 1:
                return False 
        return True 

    def enumerate_mutcluster_trees(self, delta):
        '''
        Enumerate the set of mutation cluster trees that respect 
        the sum condition of the DCFs
    
        '''

        G = nx.DiGraph()
        G.add_nodes_from([q for q in range(self.k)])
        for u,v in itertools.combinations(range(self.k),2):
            if delta[u] >= delta[v]:
                G.add_edge(u,v, weight=1)
            elif delta[u] < delta[v]:
                G.add_edge(v,u, weight=1)
  
            
        trees = nx.algorithms.tree.branchings.ArborescenceIterator(G)

        if self.sum_condition:
            return [tree for tree in trees if self.check_dcfs(tree,delta)]
        else:
            return [tree for tree in trees]
        
   
    def enumerate_cna_trees_python(self, cn_states):
        cn_states = [cn for cn in cn_states if cn != self.start_state]

        G = nx.DiGraph()
        G.add_nodes_from(cn_states)
        for u in G.nodes:
            for v in G.nodes:
                if u == v:
                    continue
                if (u[0] == 0 and not v[0] > 0) or (u[1] == 0 and not v[1] > 0):
                    continue
                G.add_edge(u,v, weight=1)

        G.add_node(self.start_state)
        for u in cn_states:
            G.add_edge(self.start_state, u,weight=1)

        cnatrees = nx.algorithms.tree.branchings.ArborescenceIterator(G)

        #check the CNA  tree to make sure we don't get a ressurrection of an allele
        def check_tree(T):
            for u,v in T.edges:
                if u[0] ==0 and v[0] > 0:
                    return False 
                if u[1] ==0 and v[1] > 1:
                    return False
            return True

        scriptS = [S for S in cnatrees if check_tree(S)]


     
        return scriptS
       


    def enumerate_cna_trees(self, cn_states):
   
        trees = clonelib.get_cna_trees(cn_states, *self.start_state )
    
        def convert_to_CNAtree(tree):
    
            S = nx.DiGraph()
            if len(tree) == 0:

                S.add_node(self.start_state)
            else:
                S.add_edges_from(tree)
       
            return S

        T_CNAS = [convert_to_CNAtree(tree) for tree in trees]
        

        return T_CNAS


   

    

        
    def fit_segment(self, ell,T_m, stis):
        """
        Fits a segment tree for the data in segment ell given mutation cluster tree T_m.
        
        This function takes a segment ID `ell` and a mutation cluster tree `T_m`, and 
        fits a segment tree for the data in the specified segment. 

        :param int ell: Segment ID.
        :param nx.DiGraph T_m: Mutation cluster tree with nodes labeled by cluster q in [k].
        :return: A list of the top n solutions.
        :rtype: list of Solutions
        """
        if self.verbose:
            print(f"Starting segment {ell}...")
        
        segtrees = []
        Tm_edges = list(T_m.edges)
        for st in stis:
            trees = st.fit(Tm_edges, self.data, ell)
            if len(trees) > 0:
                segtrees.append(trees)
            
        if len(segtrees) ==0:
            print(f"Segment {ell} failed for {Tm_edges}!")
        else:
            segtrees = concat_and_sort(segtrees)

            print(f" segment | cost | snv | cna")
        
            cost,snv, cna = segtrees[0].compute_likelihood(self.data, self.lamb)
            print(f"|{ell} | {cost} | {snv} | {cna} |")

        if self.verbose:
            print(f"Segment {ell} complete!")

        # best_tree = segtrees[0]
        # best_tree.png(f"test/s11/inf{ell}.png")
        return segtrees


    def segment_trees_inference(self, Tm, stis):
        """
        nx:DiGraph Tm: a mutation cluster tree
        iterable segments: an iterable of segments for which segtrees should be inferred, given Tm

        return list of lists of segment trees, one list per each segment
        """


        if self.cores  <= 1:
        # if True:
            segtrees = []
            for ell in stis:
                # try:
                    if self.data.num_cn_states(ell,self.thresh_prop) > 1:
                
                        segtrees.append(self.fit_segment(ell, Tm, stis[ell]))
                        
        else:
            arguments = [(ell, Tm, stis[ell]) for ell in stis 
                            if self.data.num_cn_states(ell, self.thresh_prop) > 1]
            with multiprocessing.Pool(processes=self.cores) as pool:                
                segtrees = pool.starmap(self.fit_segment, arguments, chunksize=1)
        
 
        return segtrees
   
    @timeit_decorator
    def integrate(self, Tm_edges, segtrees, restarts=1):
            
            print(f"Starting integration for {len(segtrees)} segments...")
            # ctm = ClonalTreeMerging(self.k, self.rng, top_n=self.top_n, order=self.order,
            #                         collapse=self.collapse, cell_threshold=self.cell_threshold)
            
            all_trees = []
            for i in range(restarts):
                Tm = nx.DiGraph(Tm_edges)

                #add the normal clone as the root
                root = [n for n in Tm if Tm.in_degree[n]==0][0]
                Tm.add_edge(max(Tm)+2, root) 

                
                ctm = ClonalTreeMerging(self.k, self.rng, top_n=self.top_n, order='in-place',
                                        collapse=self.collapse, cell_threshold=self.cell_threshold)
                
                top_trees = ctm.fit(segtrees, Tm, self.data, self.lamb, cores=self.cores)
                all_trees.extend(top_trees)
            
            return top_trees

    def order_segments(self, segs:set):
            
            segs = [ell for ell in segs]
            weights = [self.data.num_snvs(ell) for ell in segs]
            weights = weights/np.sum(weights)
           
            ordering = self.rng.choice(len(segs), size=len(segs), replace=False, p=weights)   
            seg_order = [segs[i] for i in ordering]
            return  seg_order

    def partition_segments(self, segments,  min_cn_states=2):
        if self.ninit_segs is None or self.ninit_segs > len(segments):
            init_segs = [ell for ell in segments 
                         if self.data.num_cn_states(ell, self.thresh_prop, include_start_state=False) >= min_cn_states and self.data.num_snvs(ell) > 0]

        else:
      
            init_segs = sorted([ell for ell in segments if 
                                self.data.num_cn_states(ell, self.thresh_prop, include_start_state=False) >= min_cn_states],
                                reverse=True, key= lambda x: self.data.num_snvs(x))
            if len(init_segs) > self.ninit_segs:
                init_segs = init_segs[:self.ninit_segs]

        
        init_segs = set(init_segs)
        

        
        remaining_segs = set(segments) -  init_segs
        infer_segs = set([ell for ell in remaining_segs if self.data.num_cn_states(ell, self.thresh_prop, include_start_state=False) > 1 and self.data.num_snvs(ell)> 0])
        place_segs = set([ell for ell in segments if self.data.num_cn_states(ell, self.thresh_prop, include_start_state=False)==1 and self.data.num_snvs(ell)> 0])

        no_snvs_segs = set([ell for ell in segments if  self.data.num_snvs(ell) ==0])

        print("Init Segs:")
        print(init_segs)

        print("Infer Segs:")
        print(infer_segs)

        print("Place Segs:")
        print(place_segs)

        print("No Snvs Segs:")
        print(no_snvs_segs)
        return init_segs, infer_segs, place_segs, no_snvs_segs
    
    def infer(self, Tm_list, stis, init_trees=None, init_order=None):
        """
        infer a clonal tree for a list of mutation cluster trees
        and a subset of segments.  

        list Tm_list: a list of networkx DiGraphs of mutation cluster trees
        iterable seg_list: a set/list of segments to infer clonal trees for each segment
        list init_trees: a list of lists of clonal trees previoyly inferred on disjoint segments from seg_list
        """
        costs = []
        all_trees = []

        #if given a list of initial trees, then initialize the integrated tree with the first list of tres in the list
        init_on_first = init_trees is not None

        if init_order is not None:
            order_dict = {ell: i for i,ell in enumerate(init_order)}

        for i,Tm in enumerate(Tm_list):
            print(f"Staring Tm {i}: {list(Tm.edges)}")
            # if set([(2, 0), (2, 1), (3, 2)]) != set(Tm.edges):
            #     continue

            segtrees = self.segment_trees_inference(Tm, stis)
      
            print("All specified segment tree inference complete!")
            if init_order is not None:
                segtrees = sorted(segtrees, key=lambda tl: order_dict[list(tl[0].ct.get_segments())[0]])
        
            if init_trees is None:
                tree_list = segtrees
            else:
                tree_list =  [init_trees[i]] + segtrees
            print("Starting integration...")
            top_trees = self.integrate(Tm, tree_list)
            print("Integration complete...")
            if len(top_trees) > 0:
                best_cost = top_trees[0].cost
                costs.append(best_cost)
                all_trees.append(top_trees)
            else:
                print(f"Integration failed for Tm_{i}")
                all_trees.append([])
                costs.append(np.Inf)
            print(f"Tm {i} complete!")

        return all_trees, costs 

    def place_snvs(self, solutions, segments):
        """
        Place SNVs that occur in segments with only a single copy number state
        in the clonal tree of each solution.

        list solutions: a list of solutions
        iterable segments: an iterable of segments that consist of only 1 copy number state
        """
        rho = {ell: {} for ell in segments}
        seg_to_snvs = {}
        states = {}
        for ell in segments:
     
            rho[ell] = {}
            cn_prop = self.data.thresholded_cn_prop(ell, self.thresh_prop,
                                                          self.start_state, include_start_state=False)
            assert len(cn_prop) == 1
            for k in cn_prop:
                state= k 
                
            states[ell] = state
            T_SNV = nx.DiGraph()
     

            T_SNV.add_edge((*state, 0,0), (*state, 1,0))
            if state != self.start_state:
                T_SNV.add_edge((*self.start_state, 0,0), (*state, 0,0))
       
            rho[ell] = {q: [T_SNV] for q in range(self.k)}
            seg_to_snvs[ell] = self.data.seg_to_snvs[ell]

        for sol in solutions:
            sol.ct.assign_genotypes(self.data, sol.phi, rho, seg_to_snvs, states, start_state=self.start_state)
            sol.ct.add_rho(rho)
            sol.update_segments()

    def place_cnas(self, solutions, segments):


        
        for ell in segments:
           states, counts = self.data.cn_states_by_seg(ell)
           setS = self.enumerate_cna_trees(states)



    def preprocess_helper(self, ell, delta):
        print(f"Segment {ell}: starting preprocessing..")
  

        stis = []
        cn_prop = self.data.thresholded_cn_prop(ell, self.thresh_prop, self.start_state)
        cn_states = set(cn_prop.keys())

        # try:
        
        if len(self.cnatrees) == 0 or ell not in self.cnatrees:
            cnatrees =  self.enumerate_cna_trees_python(cn_states)
            #  cnatrees =  self.enumerate_cna_trees(cn_states)
        else:
            cnatrees = [self.cnatrees[ell]]
        for S in cnatrees:
            st = STI(ell, S, delta, lamb=self.lamb, prop_thresh=self.thresh_prop)
            st.precompute_costs(self.data)
            stis.append(st)
    

        
        print(f"Segment {ell}: preprocessing complete")
        # except Exception as e:
            # print(f"Segment {ell} timed out enumerating CNA trees, skipping..")

 
        return ell, stis


    
    # def infer_dcfs(self):
    #    dcf_clust = DCF_Clustering(rng= self.rng, nrestarts=18, cna_restriction=1)
    # #    like, dcfs , _, _, _ = dcf_clust.decifer(self.data, np.array([0.179, 0.241, 0.32, 0.424, 0.985]) )
    # #    print(like)
    #    like, dcfs , _, _, _= dcf_clust.run(self.data, k_vals=[self.k], cores=6)
    #    self.delta = {i: dcfs[i] for i in range(len(dcfs))}
    # def infer_dcfs(self):
    #     dcf_clust = DCF_Clustering(
    #         rng=self.rng,
    #         nrestarts=18,
    #         cna_restriction=True,
    #     )

    #     _, dcfs, *_ = dcf_clust.run(
    #         self.data,
    #         k_vals=[self.k],
    #         cores=6,
    #     )

    #     return {i: dcfs[i] for i in range(len(dcfs))}
    def _export_dcf_bootstrap_analysis(
        self,
        matrix_norm_boot,
        normal_sorted_dcfs,
        boot_sorted_dcfs,
        output_dir="bootstrap_results",
        reality_matrix_norm_boot=None,
    ):
        """Save DCF tables, co-clustering plots, and ground-truth comparisons."""
        from pathlib import Path

        import matplotlib.pyplot as plt
        import numpy as np
        import pandas as pd
        from scipy.cluster.hierarchy import leaves_list, linkage
        from scipy.spatial.distance import squareform

        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        matrix_norm_boot = np.asarray(matrix_norm_boot)
        if reality_matrix_norm_boot is not None:
            reality_matrix_norm_boot = np.asarray(reality_matrix_norm_boot)
        normal_sorted_dcfs = np.asarray(normal_sorted_dcfs, dtype=float)
        boot_sorted_dcfs = np.asarray(boot_sorted_dcfs, dtype=float)

        if matrix_norm_boot.ndim != 4 or matrix_norm_boot.shape[0] != 2:
            raise ValueError(
                "matrix_norm_boot must have shape (2, snv_count, snv_count, 2)."
            )
        if matrix_norm_boot.shape[-1] != 2:
            raise ValueError(
                "The last matrix dimension must contain [different, same] counts."
            )
        if matrix_norm_boot.shape[1] != matrix_norm_boot.shape[2]:
            raise ValueError("The SNV pair dimensions must be square.")
        if reality_matrix_norm_boot is not None:
            expected_shape = (*matrix_norm_boot.shape, 2)
            if reality_matrix_norm_boot.shape != expected_shape:
                raise ValueError(
                    "reality_matrix_norm_boot must have shape "
                    "(2, snv_count, snv_count, 2, 2); the final axes are "
                    "[predicted different/same, true different/same]."
                )
            if not np.array_equal(
                reality_matrix_norm_boot.sum(axis=-1), matrix_norm_boot
            ):
                raise ValueError(
                    "Ground-truth and ordinary pair counts differ; check missing "
                    "SNV labels or pair-counting logic."
                )
        if normal_sorted_dcfs.ndim != 2 or boot_sorted_dcfs.ndim != 2:
            raise ValueError(
                "The sorted DCF arrays must have shape (replicates, clusters)."
            )
        if normal_sorted_dcfs.shape[1] != boot_sorted_dcfs.shape[1]:
            raise ValueError(
                "Normal and bootstrap runs must have the same number of clusters."
            )

        snv_count = matrix_norm_boot.shape[1]
        number_of_clusters = normal_sorted_dcfs.shape[1]
        dcf_columns = [
            f"dcf_rank_{rank}_descending"
            for rank in range(1, number_of_clusters + 1)
        ]

        normal_dcf_table = pd.DataFrame(
            normal_sorted_dcfs,
            columns=dcf_columns,
        )
        normal_dcf_table.insert(
            0,
            "replicate",
            np.arange(1, len(normal_dcf_table) + 1),
        )
        normal_dcf_table.to_csv(
            output_dir / "normal_sorted_dcfs.csv",
            index=False,
        )

        boot_dcf_table = pd.DataFrame(
            boot_sorted_dcfs,
            columns=dcf_columns,
        )
        boot_dcf_table.insert(
            0,
            "replicate",
            np.arange(1, len(boot_dcf_table) + 1),
        )
        boot_dcf_table.to_csv(
            output_dir / "bootstrap_sorted_dcfs.csv",
            index=False,
        )

        normal_counts = matrix_norm_boot[0]
        boot_counts = matrix_norm_boot[1]
        valid_normal = normal_counts.sum(axis=2)
        valid_boot = boot_counts.sum(axis=2)

        normal_rates = np.divide(
            normal_counts[:, :, 1],
            valid_normal,
            out=np.full((snv_count, snv_count), np.nan, dtype=np.float32),
            where=valid_normal > 0,
        )
        boot_rates = np.divide(
            boot_counts[:, :, 1],
            valid_boot,
            out=np.full((snv_count, snv_count), np.nan, dtype=np.float32),
            where=valid_boot > 0,
        )

        np.fill_diagonal(normal_rates, 1.0)
        np.fill_diagonal(boot_rates, 1.0)
        rate_difference = boot_rates - normal_rates

        # Use one ordering for every heatmap so panels remain comparable.
        if snv_count > 1:
            ordering_rates = np.nan_to_num(normal_rates, nan=0.0)
            ordering_rates = (ordering_rates + ordering_rates.T) / 2.0
            np.fill_diagonal(ordering_rates, 1.0)

            distance = np.clip(1.0 - ordering_rates, 0.0, 1.0)
            np.fill_diagonal(distance, 0.0)
            snv_order = leaves_list(
                linkage(
                    squareform(distance, checks=False),
                    method="average",
                )
            )
        else:
            snv_order = np.array([0], dtype=int)

        normal_ordered = normal_rates[np.ix_(snv_order, snv_order)]
        boot_ordered = boot_rates[np.ix_(snv_order, snv_order)]
        difference_ordered = rate_difference[np.ix_(snv_order, snv_order)]

        figure, axes = plt.subplots(
            1,
            3,
            figsize=(19, 6),
            constrained_layout=True,
        )

        normal_image = axes[0].imshow(
            normal_ordered,
            vmin=0.0,
            vmax=1.0,
            cmap="viridis",
            interpolation="nearest",
            aspect="auto",
        )
        axes[0].set_title("Normal co-clustering")
        axes[0].set_xlabel("SNVs")
        axes[0].set_ylabel("SNVs")

        axes[1].imshow(
            boot_ordered,
            vmin=0.0,
            vmax=1.0,
            cmap="viridis",
            interpolation="nearest",
            aspect="auto",
        )
        axes[1].set_title("Bootstrap co-clustering")
        axes[1].set_xlabel("SNVs")
        axes[1].set_ylabel("SNVs")

        finite_differences = difference_ordered[
            np.isfinite(difference_ordered)
        ]
        maximum_difference = (
            float(np.max(np.abs(finite_differences)))
            if finite_differences.size
            else 1.0
        )
        if maximum_difference == 0.0:
            maximum_difference = 1.0

        difference_image = axes[2].imshow(
            difference_ordered,
            vmin=-maximum_difference,
            vmax=maximum_difference,
            cmap="coolwarm",
            interpolation="nearest",
            aspect="auto",
        )
        axes[2].set_title("Bootstrap minus normal")
        axes[2].set_xlabel("SNVs")
        axes[2].set_ylabel("SNVs")

        if snv_count <= 40:
            positions = np.arange(snv_count)
            labels = [str(int(snv_id)) for snv_id in snv_order]
            for axis in axes:
                axis.set_xticks(positions)
                axis.set_yticks(positions)
                axis.set_xticklabels(labels, rotation=90, fontsize=6)
                axis.set_yticklabels(labels, fontsize=6)
        else:
            for axis in axes:
                axis.set_xticks([])
                axis.set_yticks([])

        figure.colorbar(
            normal_image,
            ax=[axes[0], axes[1]],
            label="Proportion of runs assigned together",
            shrink=0.8,
        )
        figure.colorbar(
            difference_image,
            ax=axes[2],
            label="Change in co-clustering rate",
            shrink=0.8,
        )
        figure.savefig(
            output_dir / "coclustering_heatmaps.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(figure)
        del normal_ordered, boot_ordered, difference_ordered

        # Plot the median and interquartile range of descending DCF ranks.
        ranks = np.arange(1, number_of_clusters + 1)
        normal_median = np.nanmedian(normal_sorted_dcfs, axis=0)
        normal_lower = np.nanpercentile(normal_sorted_dcfs, 25, axis=0)
        normal_upper = np.nanpercentile(normal_sorted_dcfs, 75, axis=0)
        boot_median = np.nanmedian(boot_sorted_dcfs, axis=0)
        boot_lower = np.nanpercentile(boot_sorted_dcfs, 25, axis=0)
        boot_upper = np.nanpercentile(boot_sorted_dcfs, 75, axis=0)

        figure, axis = plt.subplots(
            figsize=(9, 6),
            constrained_layout=True,
        )
        axis.plot(
            ranks,
            normal_median,
            marker="o",
            linewidth=2,
            color="#2166ac",
            label="Normal median",
        )
        axis.fill_between(
            ranks,
            normal_lower,
            normal_upper,
            alpha=0.20,
            color="#2166ac",
            label="Normal interquartile range",
        )
        axis.plot(
            ranks,
            boot_median,
            marker="o",
            linewidth=2,
            color="#b2182b",
            label="Bootstrap median",
        )
        axis.fill_between(
            ranks,
            boot_lower,
            boot_upper,
            alpha=0.20,
            color="#b2182b",
            label="Bootstrap interquartile range",
        )
        axis.set_title("DCF distributions by descending rank")
        axis.set_xlabel("DCF rank, largest to smallest")
        axis.set_ylabel("DCF")
        axis.set_xticks(ranks)
        axis.set_ylim(0.0, 1.05)
        axis.grid(alpha=0.25)
        axis.legend()
        figure.savefig(
            output_dir / "dcf_rank_distributions.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(figure)

        arrays = {
            "matrix_norm_boot": matrix_norm_boot,
            "normal_sorted_dcfs": normal_sorted_dcfs,
            "boot_sorted_dcfs": boot_sorted_dcfs,
            "normal_coclustering_rates": normal_rates,
            "bootstrap_coclustering_rates": boot_rates,
            "bootstrap_minus_normal": rate_difference,
            "snv_order": snv_order,
        }

        if reality_matrix_norm_boot is not None:
            # Axes: [method, SNV i, SNV j, predicted different/same,
            #        true different/same].
            true_different = (
                reality_matrix_norm_boot[0, :, :, 0, 0]
                + reality_matrix_norm_boot[0, :, :, 1, 0]
            )
            true_same = (
                reality_matrix_norm_boot[0, :, :, 0, 1]
                + reality_matrix_norm_boot[0, :, :, 1, 1]
            )
            if np.any((true_different > 0) & (true_same > 0)):
                raise ValueError("A pair has inconsistent ground-truth labels.")

            truth_rates = np.full(
                (snv_count, snv_count), np.nan, dtype=np.float32
            )
            truth_rates[true_different > 0] = 0.0
            truth_rates[true_same > 0] = 1.0
            np.fill_diagonal(truth_rates, 1.0)

            # Agreement with the true pair classification.
            normal_accuracy = np.where(
                truth_rates == 1.0, normal_rates, 1.0 - normal_rates
            )
            boot_accuracy = np.where(
                truth_rates == 1.0, boot_rates, 1.0 - boot_rates
            )
            normal_accuracy[np.isnan(truth_rates)] = np.nan
            boot_accuracy[np.isnan(truth_rates)] = np.nan
            np.fill_diagonal(normal_accuracy, 1.0)
            np.fill_diagonal(boot_accuracy, 1.0)
            accuracy_difference = boot_accuracy - normal_accuracy

            figure, axes = plt.subplots(
                1, 4, figsize=(24, 6), constrained_layout=True
            )
            truth_image = None
            for axis, values, title in zip(
                axes[:3],
                (truth_rates, normal_accuracy, boot_accuracy),
                (
                    "Ground-truth co-clustering",
                    "Normal agreement with truth",
                    "Bootstrap agreement with truth",
                ),
            ):
                truth_image = axis.imshow(
                    values[np.ix_(snv_order, snv_order)],
                    vmin=0.0,
                    vmax=1.0,
                    cmap="viridis",
                    interpolation="nearest",
                    aspect="auto",
                )
                axis.set_title(title)
                axis.set_xlabel("SNVs")
                axis.set_ylabel("SNVs")

            difference_image = axes[3].imshow(
                accuracy_difference[np.ix_(snv_order, snv_order)],
                vmin=-1.0,
                vmax=1.0,
                cmap="coolwarm",
                interpolation="nearest",
                aspect="auto",
            )
            axes[3].set_title("Bootstrap minus normal accuracy")
            axes[3].set_xlabel("SNVs")
            axes[3].set_ylabel("SNVs")

            if snv_count <= 40:
                positions = np.arange(snv_count)
                labels = [str(int(snv_id)) for snv_id in snv_order]
                for axis in axes:
                    axis.set_xticks(positions)
                    axis.set_yticks(positions)
                    axis.set_xticklabels(labels, rotation=90, fontsize=6)
                    axis.set_yticklabels(labels, fontsize=6)
            else:
                for axis in axes:
                    axis.set_xticks([])
                    axis.set_yticks([])

            figure.colorbar(
                truth_image,
                ax=axes[:3],
                label="Fraction / agreement rate",
                shrink=0.8,
            )
            figure.colorbar(
                difference_image,
                ax=axes[3],
                label="Change in accuracy",
                shrink=0.8,
            )
            figure.savefig(
                output_dir / "ground_truth_comparison_heatmaps.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(figure)

            # Each unordered SNV pair is stored twice, once in each triangle.
            # The diagonal is uncounted, so divide totals by two.
            confusion_counts = [
                reality_matrix_norm_boot[method].sum(
                    axis=(0, 1), dtype=np.int64
                ) // 2
                for method in range(2)
            ]

            def safe_ratio(numerator, denominator):
                return float(numerator / denominator) if denominator else np.nan

            performance_rows = []
            figure, axes = plt.subplots(
                1, 2, figsize=(10, 4), constrained_layout=True
            )
            for method_name, counts, axis in zip(
                ("normal", "bootstrap"), confusion_counts, axes
            ):
                tn, fn = int(counts[0, 0]), int(counts[0, 1])
                fp, tp = int(counts[1, 0]), int(counts[1, 1])
                recall = safe_ratio(tp, tp + fn)
                specificity = safe_ratio(tn, tn + fp)

                performance_rows.append(
                    {
                        "method": method_name,
                        "true_negative": tn,
                        "false_positive": fp,
                        "false_negative": fn,
                        "true_positive": tp,
                        "pairwise_accuracy": safe_ratio(
                            tp + tn, tp + tn + fp + fn
                        ),
                        "precision": safe_ratio(tp, tp + fp),
                        "recall": recall,
                        "specificity": specificity,
                        "balanced_accuracy": (
                            recall + specificity
                        ) / 2,
                    }
                )

                # Rows are true classes; columns are predicted classes.
                display_counts = counts.T
                row_totals = display_counts.sum(axis=1, keepdims=True)
                display_rates = np.divide(
                    display_counts,
                    row_totals,
                    out=np.zeros((2, 2), dtype=float),
                    where=row_totals > 0,
                )
                image = axis.imshow(
                    display_rates, vmin=0, vmax=1, cmap="Blues"
                )
                axis.set_title(method_name.capitalize())
                axis.set_xlabel("Predicted pair")
                axis.set_ylabel("True pair")
                axis.set_xticks((0, 1))
                axis.set_yticks((0, 1))
                axis.set_xticklabels(("different", "same"))
                axis.set_yticklabels(("different", "same"))

                for true_class in range(2):
                    for predicted_class in range(2):
                        axis.text(
                            predicted_class,
                            true_class,
                            f"{display_rates[true_class, predicted_class]:.1%}\n"
                            f"(n={display_counts[true_class, predicted_class]:,})",
                            ha="center",
                            va="center",
                            color=(
                                "white"
                                if display_rates[
                                    true_class, predicted_class
                                ] > 0.5
                                else "black"
                            ),
                        )

            figure.colorbar(
                image,
                ax=axes,
                label="Rate within true class",
                shrink=0.8,
            )
            figure.savefig(
                output_dir / "ground_truth_confusion_matrices.png",
                dpi=300,
                bbox_inches="tight",
            )
            plt.close(figure)
            pd.DataFrame(performance_rows).to_csv(
                output_dir / "ground_truth_pairwise_metrics.csv",
                index=False,
            )

            arrays.update(
                reality_matrix_norm_boot=reality_matrix_norm_boot,
                ground_truth_coclustering=truth_rates,
                normal_truth_accuracy=normal_accuracy,
                bootstrap_truth_accuracy=boot_accuracy,
                bootstrap_minus_normal_accuracy=accuracy_difference,
                normal_confusion_counts=confusion_counts[0],
                bootstrap_confusion_counts=confusion_counts[1],
            )

        np.savez_compressed(
            output_dir / "bootstrap_analysis_arrays.npz", **arrays
        )

        print(f"Bootstrap analysis saved in: {output_dir.resolve()}")

        result = {
            "normal_rates": normal_rates,
            "boot_rates": boot_rates,
            "rate_difference": rate_difference,
            "snv_order": snv_order,
        }
        if reality_matrix_norm_boot is not None:
            result.update(
                truth_rates=truth_rates,
                normal_truth_accuracy=normal_accuracy,
                bootstrap_truth_accuracy=boot_accuracy,
                accuracy_difference=accuracy_difference,
            )
        return result

    def infer_dcfs(self):
            import numpy as np
            import pandas as pd
            import os
            import sys
            import pickle
            from pathlib import Path

            print("infer_dcfs: consolidated restarts version")
            start_time = time.perf_counter()

            num_normal_replicates    = 1
            num_bootstrap_replicates = 5
            num_runs_per_replicate   = 10
            snv_count = self.data.m

            # Create a distinct directory so a new run cannot overwrite an older one.
            results_root = Path(
                "/home/oriw2/Pharming/pharming_output/bootstrap_results"
            )
            run_dir = results_root / (
                f"run_{time.strftime('%Y%m%d_%H%M%S')}_{os.getpid()}"
            )
            run_dir.mkdir(parents=True, exist_ok=False)
            print(f"Saving results to: {run_dir}", flush=True)

            def save_replicate(kind, replicate_id, result, cell_indices=None):
                """Save one completed replicate without leaving a partial .pkl file."""
                destination = run_dir / f"{kind}_{replicate_id + 1:02d}.pkl"
                temporary   = run_dir / f".{destination.name}.tmp"

                saved_result = dict(result)
                saved_result["replicate_id"] = replicate_id
                saved_result["k"] = self.k

                if cell_indices is not None:
                    saved_result["cell_indices"] = np.asarray(cell_indices)

                with temporary.open("wb") as file:
                    pickle.dump(saved_result, file, protocol=pickle.HIGHEST_PROTOCOL)

                os.replace(temporary, destination)
                print(f"Saved {destination}", flush=True)

            print("start dcf", flush=True)
            dcf_clust = DCF_Clustering(
                rng=self.rng,
                nrestarts=18,
                cna_restriction=1,
            )

            def best_of_n_runs(data, n_runs, label="", segs=None):
                """Call run() n_runs times on the same data and return the result
                with the lowest norm cost (result[0], lower = better).

                Each call to run() manages its own pool lifecycle, performs all
                restarts on sampled segments, refits the best on all segments, and
                returns run()'s standard 7-tuple.  The winner is selected on
                full-segment cost, not sampled-segment cost.
                """
                best_result = None
                best_cost   = np.inf
                for run_idx in range(n_runs):
                    result = dcf_clust.run(
                        data,
                        k_vals=[self.k],
                        cores=2,
                        segs=segs,
                    )
                    cost = result[0]
                    if cost < best_cost:
                        best_cost   = cost
                        best_result = result
                    print(
                        f"  {label} run {run_idx + 1}/{n_runs}: "
                        f"norm_cost={cost:.6f}"
                        + (" [best so far]" if cost == best_cost else ""),
                        flush=True,
                    )
                return best_result

            normal_replicates  = []
            normal_sorted_dcfs = []

            matrix_norm_boot = np.zeros(
                (2, snv_count, snv_count, 2),
                dtype=np.uint16,
            )
            reality_matrix_norm_boot = np.zeros(
                (2, snv_count, snv_count, 2, 2),
                dtype=np.uint16,
            )

            # ------------------------------------------------------------
            # Full-data replicates
            # ------------------------------------------------------------
            for replicate_id in range(num_normal_replicates):
                print(
                    f"Normal replicate {replicate_id + 1}/{num_normal_replicates}",
                    flush=True,
                )

                like, dcfs, _, clusters, _, _, _ = best_of_n_runs(
                    self.data,
                    num_runs_per_replicate,
                    label=f"normal-{replicate_id + 1}",
                )

                dcfs          = np.asarray(dcfs, dtype=float)
                dcf_order     = np.argsort(-dcfs)
                dcfs_sorted   = dcfs[dcf_order]
                cluster_to_rank = {
                    int(cluster_id): rank
                    for rank, cluster_id in enumerate(dcf_order, start=1)
                }

                normal_result = {
                    "like": like,
                    "dcfs": dcfs,
                    "dcfs_sorted": dcfs_sorted,
                    "cluster_to_rank": cluster_to_rank,
                    "clusters": clusters,
                }
                normal_replicates.append(normal_result)
                normal_sorted_dcfs.append(dcfs_sorted)
                save_replicate("normal", replicate_id, normal_result)

                print(
                    f"Normal replicate {replicate_id + 1} done: "
                    f"norm_cost={like:.6f}, sorted DCFs={dcfs_sorted}",
                    flush=True,
                )

            # ------------------------------------------------------------
            # Cell-bootstrap replicates
            # ------------------------------------------------------------
            boot_replicates  = []
            boot_sorted_dcfs = []

            for bootstrap_id in range(num_bootstrap_replicates):
                print(
                    f"Bootstrap replicate {bootstrap_id + 1}/{num_bootstrap_replicates}",
                    flush=True,
                )

                indices = self.rng.choice(
                    self.data.N,
                    size=self.data.N,
                    replace=True,
                )
                bootstrap_data = self.data.resample_cells(indices)

                like, dcfs, _, clusters, _, _, _ = best_of_n_runs(
                    bootstrap_data,
                    num_runs_per_replicate,
                    label=f"bootstrap-{bootstrap_id + 1}",
                )

                dcfs          = np.asarray(dcfs, dtype=float)
                dcf_order     = np.argsort(-dcfs)
                dcfs_sorted   = dcfs[dcf_order]
                cluster_to_rank = {
                    int(cluster_id): rank
                    for rank, cluster_id in enumerate(dcf_order, start=1)
                }

                boot_result = {
                    "like": like,
                    "dcfs": dcfs,
                    "dcfs_sorted": dcfs_sorted,
                    "cluster_to_rank": cluster_to_rank,
                    "clusters": clusters,
                }
                boot_replicates.append(boot_result)
                boot_sorted_dcfs.append(dcfs_sorted)
                save_replicate(
                    "bootstrap", bootstrap_id, boot_result, cell_indices=indices
                )

                print(
                    f"Bootstrap replicate {bootstrap_id + 1} done: "
                    f"norm_cost={like:.6f}, sorted DCFs={dcfs_sorted}",
                    flush=True,
                )

            # ------------------------------------------------------------
            # Ground-truth cluster labels
            # ------------------------------------------------------------
            gt_mutclust_data = pd.read_csv(
                "/home/oriw2/Pharming/n1000_c0.25_e0.035/mutclust_gt.csv"
            )
            gt_mutclust = {
                int(row["mutation"]): int(row["cluster"])
                for _, row in gt_mutclust_data.iterrows()
            }

            # ------------------------------------------------------------
            # Pairwise normal co-clustering counts
            # ------------------------------------------------------------
            for normal_rep in normal_replicates:
                for snv_i in range(snv_count):
                    segment_i = self.data.snv_to_seg[snv_i]
                    cluster_i = normal_rep["clusters"].get(segment_i, {}).get(snv_i)
                    real_cluster_i = gt_mutclust[snv_i]
                    if cluster_i is None:
                        continue

                    for snv_j in range(snv_i + 1, snv_count):
                        segment_j = self.data.snv_to_seg[snv_j]
                        cluster_j = normal_rep["clusters"].get(segment_j, {}).get(snv_j)
                        real_cluster_j = gt_mutclust[snv_j]
                        if cluster_j is None:
                            continue

                        same_cluster   = int(cluster_i == cluster_j)
                        reality_cluster = int(real_cluster_i == real_cluster_j)

                        matrix_norm_boot[0, snv_i, snv_j, same_cluster] += 1
                        matrix_norm_boot[0, snv_j, snv_i, same_cluster] += 1
                        reality_matrix_norm_boot[0, snv_i, snv_j, same_cluster, reality_cluster] += 1
                        reality_matrix_norm_boot[0, snv_j, snv_i, same_cluster, reality_cluster] += 1

            # ------------------------------------------------------------
            # Pairwise bootstrap co-clustering counts
            # ------------------------------------------------------------
            for boot_rep in boot_replicates:
                for snv_i in range(snv_count):
                    segment_i = self.data.snv_to_seg[snv_i]
                    cluster_i = boot_rep["clusters"].get(segment_i, {}).get(snv_i)
                    real_cluster_i = gt_mutclust[snv_i]
                    if cluster_i is None:
                        continue

                    for snv_j in range(snv_i + 1, snv_count):
                        segment_j = self.data.snv_to_seg[snv_j]
                        cluster_j = boot_rep["clusters"].get(segment_j, {}).get(snv_j)
                        real_cluster_j = gt_mutclust[snv_j]
                        if cluster_j is None:
                            continue

                        same_cluster   = int(cluster_i == cluster_j)
                        reality_cluster = int(real_cluster_i == real_cluster_j)

                        matrix_norm_boot[1, snv_i, snv_j, same_cluster] += 1
                        matrix_norm_boot[1, snv_j, snv_i, same_cluster] += 1
                        reality_matrix_norm_boot[1, snv_i, snv_j, same_cluster, reality_cluster] += 1
                        reality_matrix_norm_boot[1, snv_j, snv_i, same_cluster, reality_cluster] += 1

            # ------------------------------------------------------------
            # Export and finalise
            # ------------------------------------------------------------
            normal_sorted_dcfs = np.asarray(normal_sorted_dcfs, dtype=float)
            boot_sorted_dcfs   = np.asarray(boot_sorted_dcfs,   dtype=float)

            export_result  = self._export_dcf_bootstrap_analysis(
                matrix_norm_boot=matrix_norm_boot,
                normal_sorted_dcfs=normal_sorted_dcfs,
                boot_sorted_dcfs=boot_sorted_dcfs,
                output_dir=str(run_dir),
                reality_matrix_norm_boot=reality_matrix_norm_boot,
            )
            
            # ------------------------------------------------------------
            # Find stable SNVs from bootstrap co-clustering
            # ------------------------------------------------------------
            threshold_result = analyze_coclustering_thresholds(
                boot_rates=export_result["boot_rates"],
                snv_order=export_result["snv_order"],
                boot_replicates=boot_replicates,  # already in memory
                output_dir=str(run_dir),
            )

            stable_mask = threshold_result['stable_mask']
            stable_indices = np.where(stable_mask)[0]
            snv_order      = threshold_result['snv_order']
            boot_rates     = threshold_result['boot_rates']
            print(f"Stable SNVs: {stable_mask.sum()} / {len(stable_mask)}")
            
            # ------------------------------------------------------------
            # Plot stable SNV co-clustering heatmap
            # ------------------------------------------------------------
            stable_set            = set(stable_indices.tolist())
            stable_order          = np.array([s for s in snv_order if s in stable_set])
            old_to_new            = {old: new for new, old in enumerate(stable_indices)}
            stable_order_remapped = np.array([old_to_new[s] for s in stable_order])

            stable_matrix  = boot_rates[np.ix_(stable_indices, stable_indices)]
            ordered_matrix = stable_matrix[np.ix_(stable_order_remapped, stable_order_remapped)]

            import matplotlib.pyplot as plt
            fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
            img = ax.imshow(ordered_matrix, vmin=0.0, vmax=1.0, cmap="viridis",
                            interpolation="nearest", aspect="auto")
            ax.set_title(
                f"Bootstrap co-clustering — stable SNVs only\n"
                f"({stable_mask.sum()} / {len(stable_mask)} SNVs retained)"
            )
            ax.set_xlabel("SNVs")
            ax.set_ylabel("SNVs")
            ax.set_xticks([])
            ax.set_yticks([])
            fig.colorbar(img, ax=ax, label="Proportion of runs assigned together",
                         shrink=0.8)
            fig.savefig(run_dir / "stable_snv_heatmap.png", dpi=300,
                        bbox_inches="tight")
            plt.close(fig)

            # ------------------------------------------------------------
            # Rerun DeCiFer on stable SNVs to get clean DCF estimates
            # ------------------------------------------------------------
            
            # Filter data to stable SNVs
            filtered_data = filter_stable_snvs(self.data, stable_indices)

            # Rerun DeCiFer on stable SNVs with fixed k
            print("running decifer on only stable indices")
            # dcf_clust = DCF_Clustering(
            #     rng=self.rng,
            #     nrestarts=18,
            #     cna_restriction=1,
            # )
            stable_like, stable_dcfs, _, stable_clusters, _, _, _ = best_of_n_runs(
                    filtered_data,
                    num_runs_per_replicate,
                    label="stable-refit",
                )

            print(f"Stable refit DCFs: {np.round(stable_dcfs, 3)}")

            self.delta = {i: dcfs[i] for i in range(len(dcfs))}

            self.matrix_norm_boot         = matrix_norm_boot
            self.normal_sorted_dcfs       = normal_sorted_dcfs
            self.boot_sorted_dcfs         = boot_sorted_dcfs
            self.reality_matrix_norm_boot = reality_matrix_norm_boot
            
            # ------------------------------------------------------------
            # Compare DCF estimates against ground truth
            # ------------------------------------------------------------
            ground_truth_dcfs = np.array([1.0, 0.745, 0.339, 0.255, 0.143])

            # Sort all DCF arrays descending for comparison
            normal_dcfs_sorted = np.sort(normal_sorted_dcfs[0])[::-1]
            stable_dcfs_sorted = np.sort(stable_dcfs)[::-1]

            normal_mae = float(np.mean(np.abs(normal_dcfs_sorted - ground_truth_dcfs)))
            stable_mae = float(np.mean(np.abs(stable_dcfs_sorted - ground_truth_dcfs)))
            improvement = (normal_mae - stable_mae) / normal_mae * 100

            print(f"\nDCF comparison vs ground truth:")
            print(f"  Ground truth DCFs : {np.round(ground_truth_dcfs, 3)}")
            print(f"  Normal run DCFs   : {np.round(normal_dcfs_sorted, 3)}")
            print(f"  Stable refit DCFs : {np.round(stable_dcfs_sorted, 3)}")
            print(f"  Normal MAE        : {normal_mae:.4f}")
            print(f"  Stable MAE        : {stable_mae:.4f}")
            print(f"  Improvement       : {improvement:.1f}%")

            # Save to file
            with open(run_dir / "dcf_comparison.txt", "w") as f:
                f.write(f"Ground truth DCFs : {ground_truth_dcfs.tolist()}\n")
                f.write(f"Normal run DCFs   : {normal_dcfs_sorted.tolist()}\n")
                f.write(f"Stable refit DCFs : {stable_dcfs_sorted.tolist()}\n")
                f.write(f"Normal MAE        : {normal_mae:.4f}\n")
                f.write(f"Stable MAE        : {stable_mae:.4f}\n")
                f.write(f"Improvement       : {improvement:.1f}%\n")
            
            elapsed_time = time.perf_counter() - start_time
            print("Bootstrap consensus DCFs:", self.delta)
            print(f"Executed in {elapsed_time:.4f} seconds")
            # sys.exit()
    
    def preprocess(self, seg_list, delta):

        if self.cores <= 1:
            stis = {}
            dictlist = []
            for ell in seg_list:
                _, stis[ell]  = self.preprocess_helper(ell, delta)
        
        else:
            args = [(ell, delta) for ell in seg_list]
            with multiprocessing.Pool(self.cores) as pool:
                dictlist = pool.starmap(self.preprocess_helper, args)
            
            stis = {ell: vals for ell, vals in dictlist}
        return stis
    
    @timeit_decorator
    def fit(self, data, lamb=1e3, segments= None, cores=1, Tm=None):
        '''
        @params Data data: the input data (C,A,D) to fit
        @params float lamb (float): a regularization parameter the cost function
        @params list segments: the list of segment ids to fit
        @params int cores: the number of processors to use 

        Fits a clonal tree T (with assosciated genotypes) and a mapping phi of cells to clones with minimum cost
        for the input data and specified segments. 

        returns a list of the top_n Solutions to the Clonal Tree Inference with Copy Number problem (CTICN)
        ''' 
        
        self.data = data


        self.lamb = lamb 
        self.cores = cores 
        


        if segments is None:
            segments = data.segments

        init_segs, infer_segs, place_segs, no_snvs_segs = self.partition_segments(segments, min_cn_states=2)
        print(f"\nSegment partition:\ninitial segments: {len(init_segs)}\ninference segments: {len(infer_segs)}\nplace segments: {len(place_segs)}\n")
        
        print("Plowing the field.... ")
        if self.delta is None:
            self.infer_dcfs()
        # sys.exit()
        if Tm is not None:
            scriptTm = [Tm]
            for T_m in scriptTm:
                for n in T_m:
                    if n not in self.delta:
                        raise ValueError(f" Node {n} does not match a cluster id. \
                                         Each node label in the mutation cluster \
                                         tree must map to a unique value in [k] ")
        else:
            scriptTm = self.enumerate_mutcluster_trees(self.delta)


                    
    
  
       
        
        all_best_trees = []

        delta = self.delta.copy()
 
        # while loop < self.max_loops and len(scriptTm) > 0:
        print(f"DCFs delta: {delta}")
        print(f"Starting mutation cluster trees iteration with {len(scriptTm)} trees...")
        
        stis_init = self.preprocess(init_segs, delta)
    
        print("Planting the seeds.... ")
        init_order = self.order_segments(init_segs)
        print("Segment integration order:")
        print(init_order)
        init_trees, costs = self.infer(scriptTm, stis_init, init_order=init_order)

        self.clonal_trees = init_trees
    

        # return utils.concat_and_sort(init_trees)

        #identify the mutation cluster trees that yield minimum cost over the initial segments
        sorted_indices = sorted(range(len(costs)), key=lambda i: costs[i])
        if self.ninit_Tm is None or len(sorted_indices) <= self.ninit_Tm:
            smallest_indices = sorted_indices
        else:
            smallest_indices = sorted_indices[:self.ninit_Tm]
    
        
        print(f"Best mutation cluster trees:")
        for i in smallest_indices:
            print(f"{i}: {list(scriptTm[i].edges)}")
            # if i == self.ground_truth_tm:
            #     print("Including the ground truth mutation cluster tree!")
        
        best_tree_int = get_top_n(self.clonal_trees, self.top_n)
        print("Best trees after initial integration ")
        for i,sol in enumerate(best_tree_int):
            cost, snv, cna = sol.compute_likelihood(self.data, self.lamb)
            

    
        print("\nWatering the fields.... ")
        if len(infer_segs) > 0:
            init_Tm = [scriptTm[i] for i in smallest_indices]
            init_order = self.order_segments(infer_segs)
            stis_infer = self.preprocess(infer_segs, delta)
            self.clonal_trees, costs = self.infer(init_Tm, stis_infer, 
                                                    [init_trees[i] for i in smallest_indices], 
                                                    init_order = init_order )
        
        best_trees =  get_top_n(self.clonal_trees, self.top_n)

        # print(f" tree | cost | snv | cna")
        for i,b in enumerate(best_trees):
            cost, snv, cna = b.compute_likelihood(self.data, self.lamb)
            # print(f"|{i} | {cost} | {snv} | {cna} |")
            
        self.post_process(best_trees)

        self.place_snvs(best_trees, place_segs)

    
    
        print("\nHarvesting....")
        for sol in best_trees:
            sol.optimize(self.data, self.lamb)
        
        all_best_trees.append(best_trees)
        best_trees = sorted(best_trees, key=lambda x: x.cost)
        # print(f" tree | cost | snv | cna")
        for i,b in enumerate(best_trees):
            cost,snv, cna = b.compute_likelihood(self.data, self.lamb)
            # print(f"|{i} | {cost} | {snv} | {cna} |")
 
    
        best_trees = get_top_n(all_best_trees, self.top_n)
        for sol in best_trees:
            sol.prune_leaves(self.k)



        return  best_trees
        


  

    def post_process(self, sol_list):
        """
        Removes linear chain from each tree with no cells assigned and
        maps SNVs in segments with only 1 CN states 
        
        This function takes in a Solution list and post-processes the clonal tree of each solution
        such that linear chains with no cell assignments are removed from the tree. Each clonal
        tree object is modified in place. 

        :param list sol_list: a list of Solution objects
 

        """

        for sol in sol_list:
            sol.optimize(self.data, self.lamb)
            
       
        
        