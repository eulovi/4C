// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_CONSTRAINT_FRAMEWORK_EMBEDDEDMESH_INTERACTION_PAIR_NITSCHE_HPP
#define FOUR_C_CONSTRAINT_FRAMEWORK_EMBEDDEDMESH_INTERACTION_PAIR_NITSCHE_HPP

#include "4C_config.hpp"

#include "4C_constraint_framework_embeddedmesh_interaction_pair.hpp"
#include "4C_fem_general_utils_gausspoints.hpp"
#include "4C_geometry_pair_element.hpp"
#include "4C_geometry_pair_element_evaluation_functions.hpp"
#include "4C_linalg_fixedsizematrix.hpp"
#include "4C_structure_new_input.hpp"

FOUR_C_NAMESPACE_OPEN

namespace Constraints::EmbeddedMesh
{
  /**
   * \brief Coupling pair that evaluates the coupling potential in an embedded mesh configuration
   * using the Nitsche method. A coupling pair consists of an interface element and a background
   * element. This implementation is done for solid (three-dimensional) elements, therefore the
   * interface is a face element. The Nitsche method requires the evaluation of first Piola
   * Kirchhoff stresses on the interface and background elements. The evaluation of the stresses on
   * the interface element requires not only the deformation state of its DOFs but of the DOFs of
   * its parent element.
   *
   * \note The linearization of the variation of the first Piola-Kirchhoff stress in
   * evaluate_lin_variation_first_pk(...) is implemented only for the case of a St. Venant-Kirchhoff
   * material. This check is done in the constructor of this type of pair.
   */
  template <typename Interface, typename ParentInterface, typename Background>
  class SurfaceToBackgroundCouplingPairNitsche : public SolidInteractionPair
  {
   public:
    /**
     * \brief Standard Constructor
     */
    SurfaceToBackgroundCouplingPairNitsche(std::shared_ptr<Core::Elements::Element> element1,
        Core::Elements::Element* element2,
        Constraints::EmbeddedMesh::EmbeddedMeshParams& params_ptr,
        std::shared_ptr<Cut::CutWizard>& cutwizard_ptr,
        std::vector<std::shared_ptr<Cut::BoundaryCell>>& boundary_cells);

    /**
     * \brief Destructor.
     */
    ~SurfaceToBackgroundCouplingPairNitsche() override {};

    /*!
    \brief Get special visualization for a pair. This is not implemented for the Nitsche method.
    */
    void get_pair_visualization(Core::IO::VisualizationData& visualization_data,
        std::shared_ptr<Core::LinAlg::Vector<double>> vector_to_visualize,
        const Constraints::EmbeddedMesh::SolidToSolidCouplingManager* coupling_manager,
        std::shared_ptr<std::unordered_set<int>> interface_tracker) override
    {
      FOUR_C_THROW("This function is not implemented for a Nitsche pair");
    }

    //! Get face element of first element
    const Core::Elements::FaceElement& face_element_1() const { return *face_element1_; }

    //! Get parent element of first element
    const Core::Elements::Element& parent_element_1() const
    {
      return *face_element1_->parent_element();
    }

    //! @name Evaluation methods
    /**
     * \brief Evaluate the global matrices and vectors resulting from the coupling method.
     * @param discret (in) Discretization, used to get the boundary layer GIDs.
     * @param coupling_manager (in) Manager for the specific type of coupling technique
     * @param global_matrices (in) A map of sparse matrices resulting from the coupling method.
     * @param global_vectors (in) A map of FEVectors resulting from the coupling method.
     */
    void evaluate_and_assemble_coupling_contributions(const Core::FE::Discretization& discret,
        const Constraints::EmbeddedMesh::SolidToSolidCouplingManager* coupling_manager,
        std::map<std::string, std::shared_ptr<Core::LinAlg::SparseMatrix>>& global_matrices,
        std::map<std::string, std::shared_ptr<Core::LinAlg::FEVector<double>>>& global_vectors)
        override;

    /**
     * \brief Evaluate the global matrices and vectors resulting from Nitsche coupling.
     * @param discret (in) Discretization, used to get the interface GIDs.
     * @param global_penalty_interface (in/out) Penalty constraint equations derived w.r.t the
     * interface DOFs.
     * @param global_penalty_background (in/out) Penalty constraint equations derived w.r.t the
     * background DOFs.
     * @param global_penalty_interface_background (in/out) Penalty constraint equations derived
     * w.r.t the background and interface DOFs.
     * @param global_stress_parent (in/out) Constraint equations related to stresses. These are
     * derived w.r.t the DOFs related to the interface's parent element.
     * @param global_stress_background (in/out) Constraint equations related to stresses. These are
     * derived w.r.t the background DOFs.
     * @param global_stress_parent_background (in/out) Constraint equations related to stresses.
     * These are derived w.r.t. the parent and background DOFs.
     * @param global_constraint_penalty (in/out) Global penalty contribution to the residual vector.
     * @param global_constraint_stress (in/out) Global stress contribution to the residual vector.
     */
    void evaluate_and_assemble_nitsche_contributions(const Core::FE::Discretization& discret,
        Core::LinAlg::SparseMatrix& global_penalty_interface,
        Core::LinAlg::SparseMatrix& global_penalty_background,
        Core::LinAlg::SparseMatrix& global_penalty_interface_background,
        Core::LinAlg::SparseMatrix& global_stress_parent,
        Core::LinAlg::SparseMatrix& global_stress_background,
        Core::LinAlg::SparseMatrix& global_stress_parent_background,
        Core::LinAlg::FEVector<double>& global_constraint_penalty,
        Core::LinAlg::FEVector<double>& global_constraint_stress);

    /**
     * \brief Update the current displacement of the interface and background elements
     */
    void set_current_element_position(Core::FE::Discretization const& discret,
        const Core::LinAlg::Vector<double>& displacement_vector) override;

   private:
    /**
     * \brief Evaluate the local penalty-like contributions to the stiffness matrix of this coupling
     * element pair.
     * @param local_penalty_interface (in/out) Local penalty contributions derived w.r.t the
     * interface DOFs.
     * @param local_penalty_background (in/out) Local penalty contributions derived w.r.t the
     * background  DOFs.
     * @param local_penalty_interface_background (in/out) Local penalty contributions derived w.r.t
     * the interface and background DOFs.
     * @param local_constraint_penalty (in/out) Local penalty contributions to the
     * residual.
     */
    void evaluate_penalty_contributions_nitsche(
        Core::LinAlg::Matrix<Interface::n_dof_, Interface::n_dof_, double>& local_penalty_interface,
        Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double>&
            local_penalty_background,
        Core::LinAlg::Matrix<Interface::n_dof_, Background::n_dof_, double>&
            local_penalty_interface_background,
        Core::LinAlg::Matrix<Interface::n_dof_ + Background::n_dof_, 1, double>&
            local_constraint_penalty);

    /**
     * \brief Evaluate the local stress contributions of the Nitsche method for this coupling
     * element pair.
     * @param local_stress_parent (in/out) Local stress contributions derived w.r.t the interface
     * DOFs.
     * @param local_stress_background (in/out) Local stress contributions derived w.r.t the
     * background  DOFs.
     * @param local_stress_parent_background (in/out) Local stress contributions derived w.r.t the
     * interface and background DOFs.
     * @param local_constraint_stress (in/out) Local stress contributions to the residual.
     */
    void evaluate_stress_contributions_nitsche(const Core::FE::Discretization& discret,
        Core::LinAlg::Matrix<ParentInterface::n_dof_, ParentInterface::n_dof_, double>&
            local_stress_parent,
        Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double>&
            local_stress_background,
        Core::LinAlg::Matrix<ParentInterface::n_dof_, Background::n_dof_, double>&
            local_stress_parent_background,
        Core::LinAlg::Matrix<ParentInterface::n_dof_ + Background::n_dof_, 1, double>&
            local_constraint_stress);

    //! @name Visualization methods
    /**
     * \brief Write the Gauss points of the integration cells of a cut background element for
     * visualization.
     *
     * The Gauss points of the integration cells, given by the cut library in the parameter space
     * of the background element, are mapped to physical space using the reference nodal positions.
     *
     * @param cut_element_integration_points_visualization_data (in/out) Visualization data to which
     * the Gauss points are appended
     */
    void get_gauss_rule_in_cut_element_for_visualization(
        Core::IO::VisualizationData& cut_element_integration_points_visualization_data) override;

    /*!
    \brief Get the Gauss points of element1_ and element2_ for the evaluation.
    */
    void get_projected_gauss_rule_on_interface_and_background_ele_for_visualization(
        Core::IO::VisualizationData& background_integration_points_visualization_data,
        Core::IO::VisualizationData& interface_integration_points_visualization_data) override;

    //! Kinematics of parent element
    Solid::KinemType parent_element1_kinem_;

    //! Kinematics of background element
    Solid::KinemType element2_kinem_;

    //! Interface element (element_1()) as a face element, to access its parent element
    const Core::Elements::FaceElement* face_element1_ = nullptr;

    //! Initial nodal positions (and tangents) of the interface element.
    GeometryPair::ElementData<Interface, double> ele1pos_;

    //! Initial nodal positions (and tangents) of the parent element of the interface element.
    GeometryPair::ElementData<ParentInterface, double> ele1parentpos_;

    //! Initial nodal positions (and tangents) of the background element.
    GeometryPair::ElementData<Background, double> ele2pos_;

    //! Displacements of the interface element.
    GeometryPair::ElementData<Interface, double> ele1dis_;

    //! Displacements of the parent of the interface element.
    GeometryPair::ElementData<ParentInterface, double> ele1parentdis_;

    //! Displacements of the background element.
    GeometryPair::ElementData<Background, double> ele2dis_;

    //! integration rule over the interface for element1_ and element2_
    std::vector<std::tuple<Core::LinAlg::Matrix<2, 1>, Core::LinAlg::Matrix<3, 1>, double>>
        interface_integration_points_;
  };
}  // namespace Constraints::EmbeddedMesh

FOUR_C_NAMESPACE_CLOSE

#endif
