// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_CONSTRAINT_FRAMEWORK_EMBEDDEDMESH_SOLID_TO_SOLID_NITSCHE_MANAGER_HPP
#define FOUR_C_CONSTRAINT_FRAMEWORK_EMBEDDEDMESH_SOLID_TO_SOLID_NITSCHE_MANAGER_HPP

#include "4C_config.hpp"

#include "4C_constraint_framework_embeddedmesh_params.hpp"
#include "4C_constraint_framework_embeddedmesh_solid_to_solid_coupling_manager.hpp"
#include "4C_fem_discretization.hpp"
#include "4C_linalg_fevector.hpp"
#include "4C_utils_exceptions.hpp"

#include <memory>

FOUR_C_NAMESPACE_OPEN

// Forward declarations.
namespace Core::LinAlg
{
  class SparseMatrix;
}

namespace Core::IO
{
  class VisualizationManager;
}

namespace Solid
{
  namespace TimeInt
  {
    class BaseDataGlobalState;
  }
}  // namespace Solid

namespace Constraints::EmbeddedMesh
{
  class SolidInteractionPair;

  /**
   * \brief Manager for coupling embedded meshes with the Nitsche method.
   *
   * This class builds the global maps of the DOFs involved in the embedded mesh coupling, i.e.,
   * the DOFs of the boundary layer \f$\mathcal{L}\f$ (the parent elements of the interface
   * elements) and of the cut background elements \f$\mathcal{B}\f$. The coupling contributions
   * are evaluated by each interface-background element pair and assembled here.
   *
   * In an embedded mesh setting, continuity across the interface \f$\Gamma_{*}\f$ (in the
   * reference configuration) can be enforced with the coupling potential
   * \f[
   *   \mathit{\Pi}_{Coupling}
   *     = \int_{\Gamma_{*}} \boldsymbol{\lambda}_{*} \cdot
   *       \left( \mathbf{u}^{(\mathcal{L})} - \mathbf{u}^{(\mathcal{B})} \right) \mathrm{d}A_0
   *     = \int_{\Gamma_{*}} \boldsymbol{\lambda}_{*} \cdot [[\mathbf{u}]] \, \mathrm{d}A_0,
   * \f]
   * where \f$\boldsymbol{\lambda}_{*}\f$ is an unknown interface traction and
   * \f$[[\mathbf{u}]] = \mathbf{u}^{(\mathcal{L})} - \mathbf{u}^{(\mathcal{B})}\f$ is the
   * displacement gap between the boundary layer and the background.
   *
   * In the Nitsche method, \f$\boldsymbol{\lambda}_{*}\f$ is approximated by the averaged
   * traction on \f$\Gamma_{*}\f$ plus a penalty term, which vanishes for
   * \f$[[\mathbf{u}]] = \mathbf{0}\f$ and therefore keeps the method consistent:
   * \f[
   *   \boldsymbol{\lambda}_{*} \approx
   *     -\langle \mathbf{P} \rangle \cdot \mathbf{N}^{(\mathcal{L})}
   *     + \frac{\beta}{2} \, [[\mathbf{u}]],
   *   \qquad
   *   \langle \mathbf{P} \rangle
   *     = \gamma \, \mathbf{P}^{(\mathcal{L})} + (1 - \gamma) \, \mathbf{P}^{(\mathcal{B})}.
   * \f]
   * Here, \f$\mathbf{P}^{(\mathcal{L})}\f$ and \f$\mathbf{P}^{(\mathcal{B})}\f$ are the first
   * Piola-Kirchhoff stresses of the boundary layer and the background,
   * \f$\mathbf{N}^{(\mathcal{L})}\f$ is the outward unit normal of the boundary layer on
   * \f$\Gamma_{*}\f$ in the reference configuration, \f$\gamma \in [0, 1]\f$ is the average weight
   * (input parameter NITSCHE_WEIGHTING_PARAM) and \f$\beta\f$ is the stabilization parameter
   * (input parameter NITSCHE_STABILIZATION_PARAM).
   *
   * With this, the coupling potential of the Nitsche method reads
   * \f[
   *   \mathit{\Pi}_{Nitsche} = \int_{\Gamma_{*}}
   *     \left( -\langle \mathbf{P} \rangle \cdot \mathbf{N}^{(\mathcal{L})}
   *       + \frac{\beta}{2} \, [[\mathbf{u}]] \right) \cdot [[\mathbf{u}]] \, \mathrm{d}A_0.
   * \f]
   *
   * The first Piola-Kirchhoff stress \f$\mathbf{P}^{(\mathcal{L})}\f$ requires the full 3D
   * displacement gradient on \f$\Gamma_{*}\f$. The interface (face) element only provides the
   * derivatives within the interface, therefore \f$\mathbf{P}^{(\mathcal{L})}\f$ is evaluated in
   * the parent element of the interface element in the boundary layer \f$\mathcal{L}\f$. Hence,
   * \f$\mathbf{P}^{(\mathcal{L})}\f$ depends on the displacements of all nodes of the parent
   * element, and the global_stress_* matrices are built with the DOFs of the parent elements. The
   * penalty term only depends on the displacements on \f$\Gamma_{*}\f$, so the global_penalty_*
   * matrices only use the DOFs of the interface elements.
   *
   * The contributions from the stress terms are stored in the global_stress_* matrices and in
   * global_stress_constraint_. The contributions from the penalty term are stored in the
   * global_penalty_* matrices and in global_penalty_constraint_. The penalty contributions are
   * scaled with \f$\beta\f$ in scale_penalty_contributions().
   */
  class SolidToSolidNitscheManager : public SolidToSolidCouplingManager
  {
   public:
    /**
     * \brief Standard Constructor
     *
     * @param discret (in) Pointer to the discretization.
     * @param displacement_vector (in) global displacement vector.
     * @param embedded_mesh_coupling_params (in) embedded mesh coupling parameters
     * @param visualization_manager (in) visualization manager
     */
    SolidToSolidNitscheManager(std::shared_ptr<Core::FE::Discretization>& discret,
        const Core::LinAlg::Vector<double>& displacement_vector,
        Constraints::EmbeddedMesh::EmbeddedMeshParams& embedded_mesh_coupling_params,
        std::shared_ptr<Core::IO::VisualizationManager> visualization_manager);

    /**
     * \brief This method builds the global maps for the global node
     * @param displacement_vector (in) global displacement vector.
     */
    void setup(const Core::LinAlg::Vector<double>& displacement_vector) override;

    /**
     * \brief Evaluate Nitsche coupling contributions on all pairs and assemble them into the
     * global matrices.
     * @param displacement_vector (in) global displacement vector.
     */
    void evaluate_global_coupling_contributions(
        const Core::LinAlg::Vector<double>& displacement_vector) override;

    /**
     *
     */
    void add_global_force_stiffness_contributions(Solid::TimeInt::BaseDataGlobalState& data_state,
        std::shared_ptr<Core::LinAlg::SparseMatrix> stiff,
        std::shared_ptr<Core::LinAlg::Vector<double>> force) const override;

    /**
     * \brief Scale contributions from the Nitsche method with the penalty parameter.
     */
    void scale_penalty_contributions() const;

    /**
     * \brief Write output obtained in the embedded mesh
     */
    void write_output(double time, int timestep_number) override;

    /**
     * \brief Obtain the energy contribution of the embedded mesh method
     */
    double get_energy() const override
    {
      FOUR_C_THROW("get_energy() not implemented for the Nitsche strategy");
    }

   protected:
    /**
     * \brief Throw an error if setup was not called on the object prior to this function call.
     */
    inline void check_setup() const override
    {
      if (!is_setup_) FOUR_C_THROW("Setup not called on SolidToSolidNitscheManager!");
    }

    /**
     * \brief Throw an error if the global maps were not build.
     */
    inline void check_global_maps() const override
    {
      if (!is_global_maps_build_)
        FOUR_C_THROW("Global maps are not build in SolidToSolidNitscheManager!");
    }

    /**
     * \brief Check if this node is in a parent element
     */
    bool is_parent_node(Core::Nodes::Node const& node);

   private:
    /**
     * \brief Calculate the maps for the solid interface and background dofs. The calculated
     * maps are used to complete the Nitsche matrices.
     */
    void set_global_maps() override;

    //! Vector with the ids of the parent's nodes
    std::vector<int> parent_node_ids_;

    //! Row map of the solid interface DOFs.
    std::shared_ptr<Core::LinAlg::Map> interface_dof_rowmap_;

    //! Row map of the solid parent element of the interface DOFs.
    std::shared_ptr<Core::LinAlg::Map> parent_dof_rowmap_;

    //! Row map of both interface and solid background DOFs.
    std::shared_ptr<Core::LinAlg::Map> interface_and_background_dof_rowmap_;

    //! Row map of both parent and solid background DOFs.
    std::shared_ptr<Core::LinAlg::Map> parent_and_background_dof_rowmap_;

    //! Global contributions of the penalty term associated with the interface DOFs
    std::shared_ptr<Core::LinAlg::SparseMatrix> global_penalty_interface_ = nullptr;

    //! Global contributions of the penalty term associated with the background DOFs
    std::shared_ptr<Core::LinAlg::SparseMatrix> global_penalty_background_ = nullptr;

    //! Global contributions of the penalty term associated with both interface and background DOFs
    std::shared_ptr<Core::LinAlg::SparseMatrix> global_penalty_interface_background_ = nullptr;

    //! Global contributions related to the stresses. These are related to the DOFs of the parent
    //! elements.
    std::shared_ptr<Core::LinAlg::SparseMatrix> global_stress_parent_ = nullptr;

    //! Global contributions related to the stresses. These are related to the DOFs of the
    //! background elements.
    std::shared_ptr<Core::LinAlg::SparseMatrix> global_stress_background_ = nullptr;

    //! Global contributions related to the stresses. These are related to the DOFs of the parent
    //! and background elements.
    std::shared_ptr<Core::LinAlg::SparseMatrix> global_stress_parent_background_ = nullptr;

    //! Global penalty constraint vector.
    std::shared_ptr<Core::LinAlg::FEVector<double>> global_penalty_constraint_ = nullptr;

    //! Global Nitsche constraint vector.
    std::shared_ptr<Core::LinAlg::FEVector<double>> global_stress_constraint_ = nullptr;
  };

}  // namespace Constraints::EmbeddedMesh
FOUR_C_NAMESPACE_CLOSE
#endif
