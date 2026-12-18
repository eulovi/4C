// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_constraint_framework_embeddedmesh_interaction_pair_nitsche.hpp"

#include "4C_constraint_framework_embeddedmesh_solid_to_solid_nitsche_manager.hpp"
#include "4C_constraint_framework_embeddedmesh_solid_to_solid_utils.hpp"
#include "4C_cut_boundarycell.hpp"
#include "4C_cut_cutwizard.hpp"
#include "4C_cut_elementhandle.hpp"
#include "4C_cut_sidehandle.hpp"
#include "4C_fem_general_extract_values.hpp"
#include "4C_geometry_pair_element.hpp"
#include "4C_geometry_pair_element_evaluation_functions.hpp"
#include "4C_geometry_pair_line_to_surface.hpp"
#include "4C_geometry_pair_line_to_volume.hpp"
#include "4C_mat_elasthyper.hpp"
#include "4C_solid_ele.hpp"
#include "4C_solid_ele_calc_lib_nitsche.hpp"

FOUR_C_NAMESPACE_OPEN


template <typename Interface, typename ParentInterface, typename Background>
Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::SurfaceToBackgroundCouplingPairNitsche(std::shared_ptr<Core::Elements::Element>
                                                            element1,
    Core::Elements::Element* element2, Constraints::EmbeddedMesh::EmbeddedMeshParams& params_ptr,
    std::shared_ptr<Cut::CutWizard>& cutwizard_ptr,
    std::vector<std::shared_ptr<Cut::BoundaryCell>>& boundary_cells)
    : SolidInteractionPair(element1, element2, params_ptr, cutwizard_ptr, boundary_cells)
{
  // Get a pointer to the parent element of element_1()
  face_element1_ = dynamic_cast<const Core::Elements::FaceElement*>(&this->element_1());
  if (!face_element1_) FOUR_C_THROW("Cast to FaceElement failed!");
  FOUR_C_ASSERT(face_element1_->parent_element() != nullptr,
      "Parent element of the interface face is not set!");

  // The linearization of the first Piola-Kirchhoff stress neglects the derivative of the
  // material tangent, which is only exact for a St. Venant-Kirchhoff material. This material can
  // be given either directly (MAT_Struct_StVenantKirchhoff) or as a hyperelastic material with a
  // single St. Venant-Kirchhoff summand (MAT_ElastHyper with ELAST_CoupSVK).
  auto check_material = [](const Discret::Elements::Solid<3>& solid_ele)
  {
    const auto material = solid_ele.solid_material();

    bool is_stvenant_kirchhoff = material->material_type() == Core::Materials::m_stvenant;
    if (const auto* elasthyper = dynamic_cast<const Mat::ElastHyper*>(material.get()))
    {
      is_stvenant_kirchhoff = elasthyper->num_mat() == 1 &&
                              elasthyper->get_pot_summand_ptr(Core::Materials::mes_coupSVK);
    }

    if (!is_stvenant_kirchhoff)
      FOUR_C_THROW(
          "The Nitsche method for embedded meshes is only implemented for St. Venant-Kirchhoff "
          "materials, but element {} has a different material.",
          solid_ele.id());
  };

  // Get kinematics of parent and background elements
  auto* parent_solid_ele =
      dynamic_cast<const Discret::Elements::Solid<3>*>(&this->parent_element_1());
  if (!parent_solid_ele)
    FOUR_C_THROW(
        "This implementation of the embedded mesh method only works for new solid elements.");
  parent_element1_kinem_ = parent_solid_ele->kinematic_type();
  check_material(*parent_solid_ele);

  auto* background_solid_ele = dynamic_cast<const Discret::Elements::Solid<3>*>(&this->element_2());
  if (!background_solid_ele)
    FOUR_C_THROW(
        "This implementation of the embedded mesh method only works for new solid elements.");
  element2_kinem_ = background_solid_ele->kinematic_type();
  check_material(*background_solid_ele);

  // Initialize the element positions and displacement containers
  ele1pos_ = GeometryPair::InitializeElementData<Interface, double>::initialize(&this->element_1());
  ele1parentpos_ = GeometryPair::InitializeElementData<ParentInterface, double>::initialize(
      &this->parent_element_1());
  ele2pos_ =
      GeometryPair::InitializeElementData<Background, double>::initialize(&this->element_2());

  ele1dis_ = GeometryPair::InitializeElementData<Interface, double>::initialize(&this->element_1());
  ele1parentdis_ = GeometryPair::InitializeElementData<ParentInterface, double>::initialize(
      &this->parent_element_1());
  ele2dis_ =
      GeometryPair::InitializeElementData<Background, double>::initialize(&this->element_2());

  // Write the initial position of the elements
  for (int node_ele1 = 0; node_ele1 < element_1().num_point(); node_ele1++)
  {
    // nodal positions
    ele1pos_.element_position_(0 + 3 * node_ele1) = element_1().nodes()[node_ele1]->x()[0];
    ele1pos_.element_position_(1 + 3 * node_ele1) = element_1().nodes()[node_ele1]->x()[1];
    ele1pos_.element_position_(2 + 3 * node_ele1) = element_1().nodes()[node_ele1]->x()[2];
  }

  for (int node_ele1parent = 0; node_ele1parent < parent_element_1().num_point(); node_ele1parent++)
  {
    // nodal positions
    ele1parentpos_.element_position_(0 + 3 * node_ele1parent) =
        parent_element_1().nodes()[node_ele1parent]->x()[0];
    ele1parentpos_.element_position_(1 + 3 * node_ele1parent) =
        parent_element_1().nodes()[node_ele1parent]->x()[1];
    ele1parentpos_.element_position_(2 + 3 * node_ele1parent) =
        parent_element_1().nodes()[node_ele1parent]->x()[2];
  }

  for (int node_ele2 = 0; node_ele2 < element_2().num_point(); node_ele2++)
  {
    // nodal positions
    ele2pos_.element_position_(0 + 3 * node_ele2) = element_2().nodes()[node_ele2]->x()[0];
    ele2pos_.element_position_(1 + 3 * node_ele2) = element_2().nodes()[node_ele2]->x()[1];
    ele2pos_.element_position_(2 + 3 * node_ele2) = element_2().nodes()[node_ele2]->x()[2];
  }

  // From the gauss rule of the boundary cells related to this pair, set the gauss rule for the
  // interface and background element
  Constraints::EmbeddedMesh::set_gauss_rule_for_interface_and_background(get_boundary_cells(),
      ele1pos_, ele2pos_, interface_integration_points_, num_gauss_points_boundary_cell_);
}


template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::set_current_element_position(Core::FE::Discretization const& discret,
    const Core::LinAlg::Vector<double>& displacement_vector)
{
  std::vector<double> interface_dofvec_timestep = std::vector<double>();
  std::vector<double> parent_dofvec_timestep = std::vector<double>();
  std::vector<double> background_dofvec_timestep = std::vector<double>();

  Constraints::EmbeddedMesh::get_current_element_displacement(
      discret, &element_1(), displacement_vector, interface_dofvec_timestep);
  Constraints::EmbeddedMesh::get_current_element_displacement(
      discret, &parent_element_1(), displacement_vector, parent_dofvec_timestep);
  Constraints::EmbeddedMesh::get_current_element_displacement(
      discret, &element_2(), displacement_vector, background_dofvec_timestep);

  // Set the displacements of the first element
  for (int node_ele1 = 0; node_ele1 < element_1().num_point(); node_ele1++)
  {
    // nodal displacements
    ele1dis_.element_position_(0 + 3 * node_ele1) = interface_dofvec_timestep[0 + 3 * node_ele1];
    ele1dis_.element_position_(1 + 3 * node_ele1) = interface_dofvec_timestep[1 + 3 * node_ele1];
    ele1dis_.element_position_(2 + 3 * node_ele1) = interface_dofvec_timestep[2 + 3 * node_ele1];
  }

  // Set the displacements of the parent element
  for (int node_ele1parent = 0; node_ele1parent < parent_element_1().num_point(); node_ele1parent++)
  {
    // nodal positions
    ele1parentdis_.element_position_(0 + 3 * node_ele1parent) =
        parent_dofvec_timestep[0 + 3 * node_ele1parent];
    ele1parentdis_.element_position_(1 + 3 * node_ele1parent) =
        parent_dofvec_timestep[1 + 3 * node_ele1parent];
    ele1parentdis_.element_position_(2 + 3 * node_ele1parent) =
        parent_dofvec_timestep[2 + 3 * node_ele1parent];
  }

  // Set the displacements of the second element
  for (int node_ele2 = 0; node_ele2 < element_2().num_point(); node_ele2++)
  {
    // nodal displacements
    ele2dis_.element_position_(0 + 3 * node_ele2) = background_dofvec_timestep[0 + 3 * node_ele2];
    ele2dis_.element_position_(1 + 3 * node_ele2) = background_dofvec_timestep[1 + 3 * node_ele2];
    ele2dis_.element_position_(2 + 3 * node_ele2) = background_dofvec_timestep[2 + 3 * node_ele2];
  }
}


template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::evaluate_and_assemble_coupling_contributions(const Core::FE::Discretization&
                                                                  discret,
    const Constraints::EmbeddedMesh::SolidToSolidCouplingManager* coupling_manager,
    std::map<std::string, std::shared_ptr<Core::LinAlg::SparseMatrix>>& global_matrices,
    std::map<std::string, std::shared_ptr<Core::LinAlg::FEVector<double>>>& global_vectors)
{
  // Check that this manager is a Nitsche manager just to be sure that is not another manager
  const auto* nitsche_manager =
      dynamic_cast<const Constraints::EmbeddedMesh::SolidToSolidNitscheManager*>(coupling_manager);
  if (nitsche_manager == nullptr)
  {
    FOUR_C_THROW("This coupling manager is not a SolidToSolidNitscheManager.");
  }

  evaluate_and_assemble_nitsche_contributions(discret,
      *global_matrices.at("global_penalty_interface"),
      *global_matrices.at("global_penalty_background"),
      *global_matrices.at("global_penalty_interface_background"),
      *global_matrices.at("global_stress_parent"), *global_matrices.at("global_stress_background"),
      *global_matrices.at("global_stress_parent_background"),
      *global_vectors.at("global_constraint_penalty"),
      *global_vectors.at("global_constraint_stress"));
}

template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::evaluate_and_assemble_nitsche_contributions(const Core::FE::Discretization&
                                                                 discret,
    Core::LinAlg::SparseMatrix& global_penalty_interface,
    Core::LinAlg::SparseMatrix& global_penalty_background,
    Core::LinAlg::SparseMatrix& global_penalty_interface_background,
    Core::LinAlg::SparseMatrix& global_stress_parent,
    Core::LinAlg::SparseMatrix& global_stress_background,
    Core::LinAlg::SparseMatrix& global_stress_parent_background,
    Core::LinAlg::FEVector<double>& global_constraint_penalty,
    Core::LinAlg::FEVector<double>& global_constraint_stress)
{
  // Initialize variables for local penalty contributions.
  Core::LinAlg::Matrix<Interface::n_dof_, Interface::n_dof_, double> local_penalty_interface(
      Core::LinAlg::Initialization::uninitialized);
  Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double> local_penalty_background(
      Core::LinAlg::Initialization::uninitialized);
  Core::LinAlg::Matrix<Interface::n_dof_, Background::n_dof_, double>
      local_penalty_interface_background(Core::LinAlg::Initialization::uninitialized);
  Core::LinAlg::Matrix<Interface::n_dof_ + Background::n_dof_, 1, double> local_constraint_penalty(
      Core::LinAlg::Initialization::uninitialized);

  // Initialize variables for local stress contributions.
  Core::LinAlg::Matrix<ParentInterface::n_dof_, ParentInterface::n_dof_, double>
      local_stiffness_nitsche_parent_interface(Core::LinAlg::Initialization::uninitialized);
  Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double> local_stress_background(
      Core::LinAlg::Initialization::uninitialized);
  Core::LinAlg::Matrix<ParentInterface::n_dof_, Background::n_dof_, double>
      local_stress_parent_background(Core::LinAlg::Initialization::uninitialized);
  Core::LinAlg::Matrix<ParentInterface::n_dof_ + Background::n_dof_, 1, double>
      local_constraint_stress(Core::LinAlg::Initialization::uninitialized);

  // Evaluate the local penalty contributions of Nitsche method
  evaluate_penalty_contributions_nitsche(local_penalty_interface, local_penalty_background,
      local_penalty_interface_background, local_constraint_penalty);

  // Evaluate stress contributions of Nitsche method
  evaluate_stress_contributions_nitsche(discret, local_stiffness_nitsche_parent_interface,
      local_stress_background, local_stress_parent_background, local_constraint_stress);

  // Assemble into global matrices.
  assemble_local_nitsche_contributions<Interface, ParentInterface, Background>(this, discret,
      global_penalty_interface, global_penalty_background, global_penalty_interface_background,
      global_stress_parent, global_stress_background, global_stress_parent_background,
      global_constraint_penalty, global_constraint_stress, local_penalty_interface,
      local_penalty_background, local_penalty_interface_background,
      local_stiffness_nitsche_parent_interface, local_stress_background,
      local_stress_parent_background, local_constraint_penalty, local_constraint_stress);
}


/*!
 * \brief Return the Gauss points of a face element in its parent element
 */
template <int dim>
void interface_element_gp_in_solid(const Core::Elements::FaceElement& face_element,
    const Core::Elements::Element& parent_element, const double wgt, const double* gp_coord_face,
    Core::LinAlg::Matrix<dim, 1>& gp_coord_parent, Core::LinAlg::Matrix<dim, dim>& derivtrafo)
{
  Core::FE::CollectedGaussPoints intpoints =
      Core::FE::CollectedGaussPoints(1);  // reserve just for 1 entry ...
  intpoints.append(gp_coord_face[0], gp_coord_face[1], 0.0, wgt);

  // get coordinates of gauss point w.r.t. local parent coordinate system
  Core::LinAlg::SerialDenseMatrix temp_gp_coord_parent(1, dim);
  derivtrafo.clear();

  Core::FE::boundary_gp_to_parent_gp<dim>(temp_gp_coord_parent, derivtrafo, intpoints,
      parent_element.shape(), face_element.shape(), face_element.face_parent_number());

  // coordinates of the current integration point in parent coordinate system
  for (int idim = 0; idim < dim; idim++) gp_coord_parent(idim) = temp_gp_coord_parent(0, idim);
}

/**
 * \brief Kinematic and stress quantities of a solid element, evaluated at a point
 * \f$\boldsymbol{\xi}\f$ in its parameter space.
 *
 * In the Nitsche method, \f$\boldsymbol{\xi}\f$ is a Gauss point on the interface
 * \f$\Gamma_{*}\f$, mapped either into the parent element of the interface element (boundary
 * layer \f$\mathcal{L}\f$) or into the background element \f$\mathcal{B}\f$. These quantities
 * are needed to evaluate the traction \f$\mathbf{P}\mathbf{N}\f$ and its variation and
 * linearization. They are computed in evaluate_domain_quantities_at_xi().
 */
template <Core::FE::CellType celltype>
struct QuantitiesDomainEvaluatedAtXi
{
  //! Derivatives of the shape functions w.r.t. the reference coordinates,
  //! \f$\partial N_A / \partial \mathbf{X}\f$ (one column per node \f$A\f$)
  const Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::num_nodes(celltype), double> N_XYZ_;

  //! Deformation gradient \f$\mathbf{F}\f$
  const Core::LinAlg::Matrix<3, 3> defgrad_;

  //! First Piola-Kirchhoff stress \f$\mathbf{P} = \mathbf{F}\mathbf{S}\f$
  const Core::LinAlg::Matrix<3, 3> pk1_;

  //! Second Piola-Kirchhoff stress \f$\mathbf{S}\f$ (pk2_.pk2_) and the material tangent
  //! \f$\mathbb{C} = \partial \mathbf{S} / \partial \mathbf{E}\f$ (pk2_.cmat_)
  Discret::Elements::Stress<celltype> pk2_;
};


/**
 * \brief Derivatives of kinematic and stress quantities w.r.t. one displacement DOF
 * \f$d_{Aa}\f$ (node \f$A\f$, direction \f$a\f$), evaluated at a point in the element.
 *
 * They are needed for the variation of the first Piola-Kirchhoff stress,
 * \f$\partial \mathbf{P} / \partial d_{Aa}\f$, and for its linearization in
 * evaluate_lin_variation_first_pk().
 */
template <Core::FE::CellType celltype>
struct LinearizationDependencies
{
  //! Derivative of the deformation gradient,
  //! \f$\partial \mathbf{F} / \partial d_{Aa} = \mathbf{e}_a \otimes \nabla_{\mathbf{X}} N_A\f$
  Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::dim<celltype>> d_defgrad_;

  //! Derivative of the second Piola-Kirchhoff stress,
  //! \f$\partial \mathbf{S} / \partial d_{Aa} = \mathbb{C} : \partial \mathbf{E} / \partial
  //! d_{Aa}\f$
  Core::LinAlg::Matrix<3, 3> d_pk2_;
};

/**
 * \brief Evaluate necessary quantities of a domain at xi (like stress, deformation gradient, etc.)
 */
template <Core::FE::CellType celltype>
QuantitiesDomainEvaluatedAtXi<celltype> evaluate_domain_quantities_at_xi(
    const Core::FE::Discretization& discret, const Core::Elements::Element& element,
    FourC::Solid::KinemType ele_kinem_type,
    const Core::LinAlg::Matrix<Core::FE::num_nodes(celltype), 3, double> initial_position_ele,
    const std::vector<double>& ele_displacement, Core::LinAlg::Matrix<3, 1>& xi,
    Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::num_nodes(celltype), double> dxi_N)
{
  const Core::LinAlg::Tensor<double, Core::FE::dim<celltype>> xi_tensor =
      Core::LinAlg::reinterpret_as_tensor<Core::FE::dim<celltype>>(xi);

  const Discret::Elements::ElementNodes<celltype> element_nodes =
      Discret::Elements::evaluate_element_nodes<celltype>(discret, element, ele_displacement);

  const Discret::Elements::ShapeFunctionsAndDerivatives<celltype> shape_functions =
      Discret::Elements::evaluate_shape_functions_and_derivs<celltype>(xi_tensor, element_nodes);

  const Discret::Elements::JacobianMapping<celltype> jacobian_mapping =
      Discret::Elements::evaluate_jacobian_mapping<celltype>(shape_functions, element_nodes);

  Core::LinAlg::Tensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>
      deformation_gradient =
          Discret::Elements::evaluate_deformation_gradient(jacobian_mapping, element_nodes);

  const Discret::Elements::SpatialMaterialMapping<celltype> spatial_material_mapping =
      evaluate_spatial_material_mapping(jacobian_mapping, element_nodes);

  const Core::LinAlg::SymmetricTensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>
      strain = [&]()
  {
    if (ele_kinem_type == FourC::Solid::KinemType::linear)
    {
      return Discret::Elements::evaluate_linear_gl_strain(
          element_nodes, Discret::Elements::evaluate_linear_strain_gradient(jacobian_mapping));
    }
    else if (ele_kinem_type == FourC::Solid::KinemType::nonlinearTotLag)
    {
      const Core::LinAlg::SymmetricTensor<double, Core::FE::dim<celltype>, Core::FE::dim<celltype>>
          cauchygreen = evaluate_cauchy_green(spatial_material_mapping);

      return Discret::Elements::evaluate_green_lagrange_strain(cauchygreen);
    }
    else
    {
      FOUR_C_THROW(
          "kinem_type not supported for the evaluation of the first Piola-Kirchhoff stresses!");
    }
  }();

  auto* solid_ele = dynamic_cast<const Discret::Elements::Solid<3>*>(&element);
  if (!solid_ele) FOUR_C_THROW("Cast to Discret::Elements::Solid failed!");

  // Setting a parameter list (I think this is actually not used in the evaluate_material_stress
  // function, therefore I have it empty)
  Teuchos::ParameterList params;
  Mat::EvaluationContext<3> context{.total_time = nullptr,  // Do not have the time here
      .time_step_size = nullptr,                            // Do not have the time-step here
      .xi = &xi_tensor,
      .ref_coords = nullptr};

  // Setting the number of Gauss point (gp) to zero (this is later used for a warning, but not
  // relevant for calculations)
  const int gp = 0;
  Discret::Elements::ElementProperties<celltype> element_properties;
  auto pk2 = Discret::Elements::evaluate_material_stress<celltype>(*(solid_ele->solid_material()),
      element_properties, deformation_gradient, strain, params, context, gp, element.id());

  // Calculate the 1st Piola-Kirchhoff stresses
  Core::LinAlg::Matrix<3, 3> def_gradient = Core::LinAlg::make_matrix_view(deformation_gradient);
  Core::LinAlg::Matrix<3, 3> def_gradient_inv(Core::LinAlg::Initialization::zero);
  def_gradient_inv.invert(def_gradient);

  Core::LinAlg::Matrix<3, 3> pk2_matrix(Core::LinAlg::Initialization::zero);
  pk2_matrix(0, 0) = pk2.pk2_(0, 0);
  pk2_matrix(1, 1) = pk2.pk2_(1, 1);
  pk2_matrix(2, 2) = pk2.pk2_(2, 2);
  pk2_matrix(0, 1) = pk2.pk2_(0, 1);
  pk2_matrix(1, 0) = pk2.pk2_(0, 1);
  pk2_matrix(1, 2) = pk2.pk2_(1, 2);
  pk2_matrix(2, 1) = pk2.pk2_(1, 2);
  pk2_matrix(0, 2) = pk2.pk2_(0, 2);
  pk2_matrix(2, 0) = pk2.pk2_(0, 2);
  Core::LinAlg::Matrix<3, 3> pk1(Core::LinAlg::Initialization::zero);
  pk1.multiply(def_gradient, pk2_matrix);

  // Evaluate the jacobian of the background element and its inverse
  Core::LinAlg::Matrix<3, 3, double> jacobian_background(Core::LinAlg::Initialization::zero);
  jacobian_background.multiply(dxi_N, initial_position_ele);

  Core::LinAlg::Matrix<3, 3, double> jacobian_background_inv(Core::LinAlg::Initialization::zero);
  jacobian_background_inv.invert(jacobian_background);

  // Evaluate the derivatives of the shape functions with respect to the reference coordinates XYZ
  Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::num_nodes(celltype), double> dX_N(
      Core::LinAlg::Initialization::uninitialized);
  dX_N.multiply(jacobian_background_inv, dxi_N);

  // Return quantities
  QuantitiesDomainEvaluatedAtXi<celltype> quantities_domain_at_xi{dX_N, def_gradient, pk1, pk2};
  return quantities_domain_at_xi;
}


/**
 * \brief Evaluate the variation of the first Piola-Kirchhoff stress w.r.t. one displacement DOF
 * \f$d_{Aa}\f$ (node \f$A\f$, direction \f$a\f$) at a point in the element.
 *
 * With \f$\mathbf{P} = \mathbf{F}\mathbf{S}\f$,
 * \f[
 *   \frac{\partial \mathbf{P}}{\partial d_{Aa}}
 *     = \frac{\partial \mathbf{F}}{\partial d_{Aa}} \, \mathbf{S}
 *     + \mathbf{F} \, \frac{\partial \mathbf{S}}{\partial d_{Aa}},
 *   \qquad
 *   \frac{\partial \mathbf{F}}{\partial d_{Aa}} = \mathbf{e}_a \otimes \nabla_{\mathbf{X}} N_A,
 *   \qquad
 *   \frac{\partial \mathbf{S}}{\partial d_{Aa}}
 *     = \mathbb{C} : \frac{\partial \mathbf{E}}{\partial d_{Aa}},
 * \f]
 * where the derivative of the strain depends on the kinematic type of the element:
 * \f[
 *   \frac{\partial \mathbf{E}}{\partial d_{Aa}} =
 *   \begin{cases}
 *     \operatorname{sym}\left( \mathbf{F}^\mathsf{T} \dfrac{\partial \mathbf{F}}{\partial d_{Aa}}
 *       \right) & \text{nonlinear kinematics (total Lagrangian)}, \\[1ex]
 *     \operatorname{sym}\left( \dfrac{\partial \mathbf{F}}{\partial d_{Aa}} \right)
 *       & \text{linear kinematics}.
 *   \end{cases}
 * \f]
 *
 * @param num_node (in) Local index \f$A\f$ of the node in the element
 * @param n_dir (in) Direction \f$a\f$ of the DOF (0, 1 or 2)
 * @param quantities_domain_at_xi (in) Shape function derivatives, deformation gradient,
 * stresses and material tangent at the evaluation point
 * @param kinem_type (in) Kinematic type of the element
 * @return Tuple of the variation \f$\partial \mathbf{P} / \partial d_{Aa}\f$ and the
 * LinearizationDependencies (\f$\partial \mathbf{F} / \partial d_{Aa}\f$ and
 * \f$\partial \mathbf{S} / \partial d_{Aa}\f$), which are used in
 * evaluate_lin_variation_first_pk()
 */
template <Core::FE::CellType celltype>
std::tuple<Core::LinAlg::Matrix<3, 3>, LinearizationDependencies<celltype>>
evaluate_variation_first_pk_at_node_dir(const unsigned int num_node, const unsigned int n_dir,
    const QuantitiesDomainEvaluatedAtXi<celltype>& quantities_domain_at_xi,
    const FourC::Solid::KinemType kinem_type)
{
  LinearizationDependencies<celltype> linearization_dependencies;

  // Get the variation of the deformation gradient at a node and direction
  linearization_dependencies.d_defgrad_.put_scalar(0.0);
  for (int i_dim = 0; i_dim < Core::FE::dim<celltype>; i_dim++)
    linearization_dependencies.d_defgrad_(n_dir, i_dim) =
        quantities_domain_at_xi.N_XYZ_(i_dim, num_node);

  // Get the variation of the strains at a node and direction
  Core::LinAlg::Matrix<3, 3> d_strain(Core::LinAlg::Initialization::zero);
  if (kinem_type == FourC::Solid::KinemType::linear)
  {
    // Evaluate the derivative of the linear strain
    for (int i_dim = 0; i_dim < Core::FE::dim<celltype>; ++i_dim)
    {
      d_strain(n_dir, i_dim) += 0.5 * quantities_domain_at_xi.N_XYZ_(i_dim, num_node);
      d_strain(i_dim, n_dir) += 0.5 * quantities_domain_at_xi.N_XYZ_(i_dim, num_node);
    }
  }
  else if (kinem_type == FourC::Solid::KinemType::nonlinearTotLag)
  {
    // Evaluate the derivative of the Green-Lagrange strain
    Core::LinAlg::Matrix<3, 3> d_defgradT_defgrad(Core::LinAlg::Initialization::zero);
    d_defgradT_defgrad.multiply_tn(
        linearization_dependencies.d_defgrad_, quantities_domain_at_xi.defgrad_);
    d_strain.update(0.5, d_defgradT_defgrad, 1.0);

    Core::LinAlg::Matrix<3, 3> defgradT_d_defgrad(Core::LinAlg::Initialization::zero);
    defgradT_d_defgrad.multiply_tn(
        quantities_domain_at_xi.defgrad_, linearization_dependencies.d_defgrad_);
    d_strain.update(0.5, defgradT_d_defgrad, 1.0);
  }
  else
    FOUR_C_THROW(
        "kinem_type not supported for the evaluation of the first Piola-Kirchhoff stresses!");

  Core::LinAlg::Matrix<6, 1> d_strain_voigt(Core::LinAlg::Initialization::zero);
  d_strain_voigt(0) = d_strain(0, 0);
  d_strain_voigt(1) = d_strain(1, 1);
  d_strain_voigt(2) = d_strain(2, 2);
  d_strain_voigt(3) = 2 * d_strain(0, 1);
  d_strain_voigt(4) = 2 * d_strain(1, 2);
  d_strain_voigt(5) = 2 * d_strain(0, 2);

  // Get the variation of the second Piola-Kirchhoff stress at a node and direction
  Core::LinAlg::Matrix<6, 1> d_pk2_voigt(Core::LinAlg::Initialization::zero);
  d_pk2_voigt.multiply(
      make_stress_like_voigt_view(quantities_domain_at_xi.pk2_.cmat_), d_strain_voigt);

  linearization_dependencies.d_pk2_.put_scalar(0.0);
  linearization_dependencies.d_pk2_(0, 0) = d_pk2_voigt(0);
  linearization_dependencies.d_pk2_(1, 1) = d_pk2_voigt(1);
  linearization_dependencies.d_pk2_(2, 2) = d_pk2_voigt(2);
  linearization_dependencies.d_pk2_(0, 1) = d_pk2_voigt(3);
  linearization_dependencies.d_pk2_(1, 0) = d_pk2_voigt(3);
  linearization_dependencies.d_pk2_(1, 2) = d_pk2_voigt(4);
  linearization_dependencies.d_pk2_(2, 1) = d_pk2_voigt(4);
  linearization_dependencies.d_pk2_(0, 2) = d_pk2_voigt(5);
  linearization_dependencies.d_pk2_(2, 0) = d_pk2_voigt(5);

  // Get the variation of the first Piola-Kirchhoff stresses at a node and direction
  Core::LinAlg::Matrix<3, 3> d_defgrad_pk2(Core::LinAlg::Initialization::zero);
  Core::LinAlg::Matrix<3, 3> pk2_matrix(Core::LinAlg::Initialization::zero);
  for (int i_dim = 0; i_dim < Core::FE::dim<celltype>; i_dim++)
    for (int j_dim = 0; j_dim < Core::FE::dim<celltype>; j_dim++)
      pk2_matrix(i_dim, j_dim) = quantities_domain_at_xi.pk2_.pk2_(i_dim, j_dim);
  d_defgrad_pk2.multiply(linearization_dependencies.d_defgrad_, pk2_matrix);

  Core::LinAlg::Matrix<3, 3> defgrad_d_pk2(Core::LinAlg::Initialization::zero);
  defgrad_d_pk2.multiply(quantities_domain_at_xi.defgrad_, linearization_dependencies.d_pk2_);

  // set d_pk1_node_dir to zero for safety
  Core::LinAlg::Matrix<3, 3> d_pk1_node_dir(Core::LinAlg::Initialization::zero);
  d_pk1_node_dir.update(1.0, d_defgrad_pk2, 1.0);
  d_pk1_node_dir.update(1.0, defgrad_d_pk2, 1.0);

  return {d_pk1_node_dir, linearization_dependencies};
}

/**
 * \brief Evaluate the linearization of the variation of the first Piola-Kirchhoff stress, i.e.,
 * its second derivative w.r.t. two displacement DOFs \f$d_{Aa}\f$ (node \f$A\f$, direction
 * \f$a\f$) and \f$d_{Bb}\f$ (node \f$B\f$, direction \f$b\f$).
 *
 * With \f$\mathbf{P} = \mathbf{F}\mathbf{S}\f$, and since \f$\mathbf{F}\f$ is linear in the
 * displacements,
 * \f[
 *   \frac{\partial^2 \mathbf{P}}{\partial d_{Aa} \, \partial d_{Bb}}
 *     = \frac{\partial \mathbf{F}}{\partial d_{Aa}} \frac{\partial \mathbf{S}}{\partial d_{Bb}}
 *     + \frac{\partial \mathbf{F}}{\partial d_{Bb}} \frac{\partial \mathbf{S}}{\partial d_{Aa}}
 *     + \mathbf{F} \left( \mathbb{C} :
 *       \frac{\partial^2 \mathbf{E}}{\partial d_{Aa} \, \partial d_{Bb}} \right),
 *   \qquad
 *   \frac{\partial^2 \mathbf{E}}{\partial d_{Aa} \, \partial d_{Bb}}
 *     = \operatorname{sym}\left( \frac{\partial \mathbf{F}}{\partial d_{Aa}}^\mathsf{T}
 *       \frac{\partial \mathbf{F}}{\partial d_{Bb}} \right).
 * \f]
 * The derivatives \f$\partial \mathbf{F} / \partial d\f$ and \f$\partial \mathbf{S} / \partial d\f$
 * are taken from the LinearizationDependencies of the two DOFs. The result is needed for the
 * stiffness contribution of the symmetric Nitsche term
 * \f$-\int_{\Gamma_{*}} \langle \delta\mathbf{P} \rangle \mathbf{N} \cdot [[\mathbf{u}]] \,
 * \mathrm{d}A_0\f$.
 *
 * \note This function is implemented only for solid elements with a St. Venant-Kirchhoff material.
 *
 * @param lin_dependencies_d_dof (in) Derivatives of \f$\mathbf{F}\f$ and \f$\mathbf{S}\f$ w.r.t.
 * the DOF \f$d_{Aa}\f$ of the variation
 * @param lin_dependencies_dof (in) Derivatives of \f$\mathbf{F}\f$ and \f$\mathbf{S}\f$ w.r.t.
 * the DOF \f$d_{Bb}\f$ of the linearization
 * @param quantities_domain_at_xi (in) Deformation gradient, stresses and material tangent at the
 * evaluation point
 * @return Second derivative \f$\partial^2 \mathbf{P} / (\partial d_{Aa} \, \partial d_{Bb})\f$
 */
template <Core::FE::CellType celltype>
Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::dim<celltype>>
evaluate_lin_variation_first_pk(const LinearizationDependencies<celltype>& lin_dependencies_d_dof,
    const LinearizationDependencies<celltype>& lin_dependencies_dof,
    const QuantitiesDomainEvaluatedAtXi<celltype>& quantities_domain_at_xi)
{
  // Get the linearization of the virtual Green-Lagrange strains
  Core::LinAlg::Matrix<3, 3> lin_d_glstrain(Core::LinAlg::Initialization::zero);
  Core::LinAlg::Matrix<3, 3> d_defgradT_lin_defgrad(Core::LinAlg::Initialization::zero);
  d_defgradT_lin_defgrad.multiply_tn(
      lin_dependencies_d_dof.d_defgrad_, lin_dependencies_dof.d_defgrad_);
  lin_d_glstrain.update(0.5, d_defgradT_lin_defgrad, 1.0);

  Core::LinAlg::Matrix<3, 3> lin_defgradT_d_defgrad(Core::LinAlg::Initialization::zero);
  lin_defgradT_d_defgrad.multiply_tn(
      lin_dependencies_dof.d_defgrad_, lin_dependencies_d_dof.d_defgrad_);
  lin_d_glstrain.update(0.5, lin_defgradT_d_defgrad, 1.0);

  Core::LinAlg::Matrix<6, 1> lin_d_glstrain_voigt(Core::LinAlg::Initialization::zero);
  lin_d_glstrain_voigt(0) = lin_d_glstrain(0, 0);
  lin_d_glstrain_voigt(1) = lin_d_glstrain(1, 1);
  lin_d_glstrain_voigt(2) = lin_d_glstrain(2, 2);
  lin_d_glstrain_voigt(3) = 2 * lin_d_glstrain(0, 1);
  lin_d_glstrain_voigt(4) = 2 * lin_d_glstrain(1, 2);
  lin_d_glstrain_voigt(5) = 2 * lin_d_glstrain(0, 2);

  // Get the linearization of the variation of the second Piola-Kirchhoff stress
  Core::LinAlg::Matrix<6, 1> lin_d_pk2_voigt(Core::LinAlg::Initialization::zero);
  lin_d_pk2_voigt.multiply(
      make_stress_like_voigt_view(quantities_domain_at_xi.pk2_.cmat_), lin_d_glstrain_voigt);

  Core::LinAlg::Matrix<3, 3> lin_d_pk2(Core::LinAlg::Initialization::zero);
  lin_d_pk2.put_scalar(0.0);
  lin_d_pk2(0, 0) = lin_d_pk2_voigt(0);
  lin_d_pk2(1, 1) = lin_d_pk2_voigt(1);
  lin_d_pk2(2, 2) = lin_d_pk2_voigt(2);
  lin_d_pk2(0, 1) = lin_d_pk2_voigt(3);
  lin_d_pk2(1, 0) = lin_d_pk2_voigt(3);
  lin_d_pk2(1, 2) = lin_d_pk2_voigt(4);
  lin_d_pk2(2, 1) = lin_d_pk2_voigt(4);
  lin_d_pk2(0, 2) = lin_d_pk2_voigt(5);
  lin_d_pk2(2, 0) = lin_d_pk2_voigt(5);

  // Calculate the linearization of the variation of the first Piola-Kirchhoff stresses
  Core::LinAlg::Matrix<Core::FE::dim<celltype>, Core::FE::dim<celltype>> lin_d_pk1(
      Core::LinAlg::Initialization::zero);

  Core::LinAlg::Matrix<3, 3> d_defgrad_lin_pk2(Core::LinAlg::Initialization::zero);
  d_defgrad_lin_pk2.multiply(lin_dependencies_d_dof.d_defgrad_, lin_dependencies_dof.d_pk2_);
  lin_d_pk1.update(1.0, d_defgrad_lin_pk2, 1.0);

  Core::LinAlg::Matrix<3, 3> lin_defgrad_d_pk2(Core::LinAlg::Initialization::zero);
  lin_defgrad_d_pk2.multiply(lin_dependencies_dof.d_defgrad_, lin_dependencies_d_dof.d_pk2_);
  lin_d_pk1.update(1.0, lin_defgrad_d_pk2, 1.0);

  Core::LinAlg::Matrix<3, 3> defgrad_lin_d_pk2(Core::LinAlg::Initialization::zero);
  defgrad_lin_d_pk2.multiply(quantities_domain_at_xi.defgrad_, lin_d_pk2);
  lin_d_pk1.update(1.0, defgrad_lin_d_pk2, 1.0);

  return lin_d_pk1;
}


template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::evaluate_stress_contributions_nitsche(const Core::FE::Discretization& discret,
    Core::LinAlg::Matrix<ParentInterface::n_dof_, ParentInterface::n_dof_, double>&
        local_stress_parent,
    Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double>& local_stress_background,
    Core::LinAlg::Matrix<ParentInterface::n_dof_, Background::n_dof_, double>&
        local_stress_parent_background,
    Core::LinAlg::Matrix<ParentInterface::n_dof_ + Background::n_dof_, 1, double>&
        local_constraint_stress)
{
  // The following calculations are meant for 3D elements, therefore check the dimension of the
  // interface's parent element and the background element.
  FOUR_C_ASSERT(ParentInterface::element_dim_ == 3 or Background::element_dim_ == 3,
      "The following implementation is only for 3d elements.");

  // Initialize the local stress matrices.
  local_stress_parent.put_scalar(0.0);
  local_stress_background.put_scalar(0.0);
  local_stress_parent_background.put_scalar(0.0);
  local_constraint_stress.put_scalar(0.0);

  // Initialize variables for shape function values.
  Core::LinAlg::Matrix<1, Interface::n_nodes_, double> N_interface(
      Core::LinAlg::Initialization::zero);
  Core::LinAlg::Matrix<1, ParentInterface::n_nodes_, double> N_parent(
      Core::LinAlg::Initialization::zero);
  Core::LinAlg::Matrix<1, Background::n_nodes_, double> N_background(
      Core::LinAlg::Initialization::zero);

  // Matrix for derivatives of the shape functions with respect to the parametric coordinates
  Core::LinAlg::Matrix<ParentInterface::element_dim_, ParentInterface::n_nodes_, double> dN_parent(
      Core::LinAlg::Initialization::zero);
  Core::LinAlg::Matrix<Background::element_dim_, Background::n_nodes_, double> dN_background(
      Core::LinAlg::Initialization::zero);

  // Get nodal initial position of parent and background elements
  Core::LinAlg::Matrix<Interface::n_nodes_, 3, double> nodal_initpos_interface(
      Core::LinAlg::Initialization::zero);
  for (int i_dim = 0; i_dim < 3; i_dim++)
    for (unsigned int i_interface_node = 0; i_interface_node < Interface::n_nodes_;
        i_interface_node++)
      nodal_initpos_interface(i_interface_node, i_dim) =
          ele1pos_.element_position_(i_dim + 3 * i_interface_node);

  Core::LinAlg::Matrix<ParentInterface::n_nodes_, 3, double> nodal_initpos_parent(
      Core::LinAlg::Initialization::zero);
  for (int i_dim = 0; i_dim < 3; i_dim++)
    for (unsigned int i_parent_node = 0; i_parent_node < ParentInterface::n_nodes_; i_parent_node++)
      nodal_initpos_parent(i_parent_node, i_dim) =
          ele1parentpos_.element_position_(i_dim + 3 * i_parent_node);

  Core::LinAlg::Matrix<Background::n_nodes_, 3, double> nodal_initpos_background(
      Core::LinAlg::Initialization::zero);
  for (int i_dim = 0; i_dim < 3; i_dim++)
    for (unsigned int i_background_node = 0; i_background_node < Background::n_nodes_;
        i_background_node++)
      nodal_initpos_background(i_background_node, i_dim) =
          ele2pos_.element_position_(i_dim + 3 * i_background_node);

  // Get nodal displacement of parent and background elements
  std::vector<double> nodal_disp_parent;
  for (unsigned int i_n_dof = 0; i_n_dof < ParentInterface::n_dof_; i_n_dof++)
    nodal_disp_parent.push_back(ele1parentdis_.element_position_(i_n_dof));

  std::vector<double> nodal_disp_background;
  for (unsigned int i_n_dof = 0; i_n_dof < Background::n_dof_; i_n_dof++)
    nodal_disp_background.push_back(ele2dis_.element_position_(i_n_dof));

  // Calculate the stress contributions to stiffness.
  // Gauss point loop
  for (size_t it_gp = 0; it_gp < interface_integration_points_.size(); it_gp++)
  {
    auto& [xi_interface, xi_background, weight] = interface_integration_points_[it_gp];
    double determinant_interface = Constraints::EmbeddedMesh::get_determinant_interface_element(
        xi_interface, this->element_1());

    // To evaluate the first Piola-Kirchhoff stresses in the parent element of the face element, we
    // need to obtain the corresponding coordinates of the Gauss points of the face element
    // projected into its parent element
    Core::LinAlg::Matrix<3, 1> xi_parent(Core::LinAlg::Initialization::zero);
    Core::LinAlg::Matrix<3, 3> temp;
    interface_element_gp_in_solid<Interface::spatial_dim_>(
        face_element_1(), parent_element_1(), 1., xi_interface.data(), xi_parent, temp);

    // Clear the shape function matrices
    N_interface.clear();
    N_parent.clear();
    N_background.clear();
    dN_parent.clear();
    dN_background.clear();

    GeometryPair::EvaluateShapeFunction<Interface>::evaluate(
        N_interface, xi_interface, ele1pos_.shape_function_data_);
    GeometryPair::EvaluateShapeFunction<ParentInterface>::evaluate(
        N_parent, xi_parent, ele1parentpos_.shape_function_data_);
    GeometryPair::EvaluateShapeFunction<Background>::evaluate(
        N_background, xi_background, ele2pos_.shape_function_data_);

    GeometryPair::EvaluateShapeFunction<ParentInterface>::evaluate_deriv1(
        dN_parent, xi_parent, ele1parentpos_.shape_function_data_);
    GeometryPair::EvaluateShapeFunction<Background>::evaluate_deriv1(
        dN_background, xi_background, ele2pos_.shape_function_data_);

    // Obtain the normal in the reference configuration of the interface at xi
    Core::LinAlg::Matrix<3, 1, double> unit_normal_interface;
    GeometryPair::evaluate_face_normal<Interface>(xi_interface, ele1pos_, unit_normal_interface);

    // evaluate first Piola-Kirchhoff stress and other necessary quantities on the interface at xi
    auto quantities_at_xi_parent =
        evaluate_domain_quantities_at_xi<ParentInterface::discretization_>(discret,
            parent_element_1(), parent_element1_kinem_, nodal_initpos_parent, nodal_disp_parent,
            xi_parent, dN_parent);

    // evaluate first Piola-Kirchhoff stress and other necessary quantities on the background at xi
    auto quantities_at_xi_background =
        evaluate_domain_quantities_at_xi<Background::discretization_>(discret, element_2(),
            element2_kinem_, nodal_initpos_background, nodal_disp_background, xi_background,
            dN_background);

    // evaluate the weighted difference between the first Piola-Kirchhoff stresses of the interface
    // and the background
    Core::LinAlg::Matrix<3, 1> traction_pk1_interface(Core::LinAlg::Initialization::zero);
    traction_pk1_interface.multiply(quantities_at_xi_parent.pk1_, unit_normal_interface);

    Core::LinAlg::Matrix<3, 1> traction_pk1_background(Core::LinAlg::Initialization::zero);
    traction_pk1_background.multiply(quantities_at_xi_background.pk1_, unit_normal_interface);

    Core::LinAlg::Matrix<3, 1> traction_pk1_weighted(Core::LinAlg::Initialization::zero);
    for (int i_dim = 0; i_dim < 3; ++i_dim)
      traction_pk1_weighted(i_dim) =
          params_.nitsche_average_weight_param_ * traction_pk1_interface(i_dim) +
          (1.0 - params_.nitsche_average_weight_param_) * traction_pk1_background(i_dim);

    // Evaluate gap between interface and background at this gauss point
    Core::LinAlg::Matrix<3, 1> displacement_at_xi_interface(Core::LinAlg::Initialization::zero);
    for (unsigned int i_dir = 0; i_dir < 3; ++i_dir)
    {
      for (unsigned int i_interface = 0; i_interface < Interface::n_nodes_; ++i_interface)
        displacement_at_xi_interface(i_dir) +=
            N_interface(i_interface) * this->ele1dis_.element_position_(i_interface * 3 + i_dir);
    }

    Core::LinAlg::Matrix<3, 1> displacement_at_xi_background(Core::LinAlg::Initialization::zero);
    for (unsigned int i_dir = 0; i_dir < 3; ++i_dir)
    {
      for (unsigned int i_background = 0; i_background < Background::n_nodes_; ++i_background)
        displacement_at_xi_background(i_dir) +=
            N_background(i_background) * this->ele2dis_.element_position_(i_background * 3 + i_dir);
    }

    Core::LinAlg::Matrix<3, 1> gap_at_xi(Core::LinAlg::Initialization::zero);
    for (unsigned int i_dir = 0; i_dir < 3; ++i_dir)
      gap_at_xi(i_dir) = displacement_at_xi_interface(i_dir) - displacement_at_xi_background(i_dir);

    // As the calculations of the first Piola-Kirchhoff stresses are done in the parent element of
    // the face element, we need the locations of the dofs of the interface in its parent element.
    // These locations are saved in a vector and used for calculating the contributions to the
    // stiffness matrix.
    std::vector<int> id_nodes_parent_ele;
    auto nodes_parent_ele = parent_element_1().nodes();
    for (int inode = 0; inode < parent_element_1().num_node(); ++inode)
      id_nodes_parent_ele.push_back(nodes_parent_ele[inode]->id());

    std::unordered_map<int, int> interface_solid_index;
    interface_solid_index.reserve(id_nodes_parent_ele.size());
    for (long unsigned int i = 0; i < id_nodes_parent_ele.size(); ++i)
      interface_solid_index[id_nodes_parent_ele[i]] = i;

    std::vector<int> id_nodes_face_ele;
    auto nodes_face_ele = face_element_1().nodes();
    for (int inode = 0; inode < face_element_1().num_node(); ++inode)
      id_nodes_face_ele.push_back(nodes_face_ele[inode]->id());

    std::vector<unsigned int> nodes_interface_locations;
    nodes_interface_locations.reserve(Interface::n_nodes_);

    for (int node : id_nodes_face_ele)
    {
      auto it = interface_solid_index.find(node);
      if (it != interface_solid_index.end())
      {
        nodes_interface_locations.push_back(it->second);
      }
    }

    // Build helper stiffness matrices
    Core::LinAlg::Matrix<ParentInterface::n_dof_, ParentInterface::n_dof_, double>
        d_pk1_parent_disp_interface(Core::LinAlg::Initialization::zero);

    for (unsigned int i_parent_node = 0; i_parent_node < ParentInterface::n_nodes_; i_parent_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [d_pk1_i_interface, _] = evaluate_variation_first_pk_at_node_dir(
            i_parent_node, i_dir, quantities_at_xi_parent, parent_element1_kinem_);

        Core::LinAlg::Matrix<3, 1> traction_d_pk1_i_interface(Core::LinAlg::Initialization::zero);
        traction_d_pk1_i_interface.multiply(d_pk1_i_interface, unit_normal_interface);

        for (unsigned int j_interface_node = 0; j_interface_node < Interface::n_nodes_;
            j_interface_node++)
        {
          for (unsigned int j_dir = 0; j_dir < 3; j_dir++)
          {
            d_pk1_parent_disp_interface(i_parent_node * 3 + i_dir,
                nodes_interface_locations[j_interface_node] * 3 + j_dir) -=
                traction_d_pk1_i_interface(j_dir) * N_interface(j_interface_node) *
                params_.nitsche_average_weight_param_ * weight * determinant_interface;
          }
        }
      }
    local_stress_parent.update(1.0, d_pk1_parent_disp_interface, 1.0);
    local_stress_parent.update_t(1.0, d_pk1_parent_disp_interface, 1.0);


    for (unsigned int i_parent_node = 0; i_parent_node < ParentInterface::n_nodes_; i_parent_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [_, lin_dependencies_i_interface] = evaluate_variation_first_pk_at_node_dir(
            i_parent_node, i_dir, quantities_at_xi_parent, parent_element1_kinem_);

        for (unsigned int j_parent_node = 0; j_parent_node < ParentInterface::n_nodes_;
            j_parent_node++)
        {
          for (unsigned int j_dir = 0; j_dir < 3; j_dir++)
          {
            auto [_, lin_dependencies_j_interface] = evaluate_variation_first_pk_at_node_dir(
                j_parent_node, j_dir, quantities_at_xi_parent, parent_element1_kinem_);

            auto lin_d_pk1 = evaluate_lin_variation_first_pk(lin_dependencies_i_interface,
                lin_dependencies_j_interface, quantities_at_xi_parent);
            Core::LinAlg::Matrix<3, 1> traction_lin_var_pk1(Core::LinAlg::Initialization::zero);
            traction_lin_var_pk1.multiply(lin_d_pk1, unit_normal_interface);

            local_stress_parent(i_parent_node * 3 + i_dir, j_parent_node * 3 + j_dir) -=
                (traction_lin_var_pk1(0) * gap_at_xi(0) + traction_lin_var_pk1(1) * gap_at_xi(1) +
                    traction_lin_var_pk1(2) * gap_at_xi(2)) *
                params_.nitsche_average_weight_param_ * weight * determinant_interface;
          }
        }
      }


    for (unsigned int i_parent_node = 0; i_parent_node < ParentInterface::n_nodes_; i_parent_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [d_pk1_i_parent, _] = evaluate_variation_first_pk_at_node_dir(
            i_parent_node, i_dir, quantities_at_xi_parent, parent_element1_kinem_);

        Core::LinAlg::Matrix<3, 1> traction_d_pk1_i_parent(Core::LinAlg::Initialization::zero);
        traction_d_pk1_i_parent.multiply(d_pk1_i_parent, unit_normal_interface);

        for (unsigned int j_background_node = 0; j_background_node < Background::n_nodes_;
            j_background_node++)
          for (unsigned int j_dir = 0; j_dir < 3; j_dir++)
          {
            local_stress_parent_background(
                i_parent_node * 3 + i_dir, j_background_node * 3 + j_dir) +=
                traction_d_pk1_i_parent(j_dir) * N_background(j_background_node) *
                params_.nitsche_average_weight_param_ * weight * determinant_interface;
          }
      }

    for (unsigned int i_interface_node = 0; i_interface_node < Interface::n_nodes_;
        i_interface_node++)
      for (unsigned int j_background_node = 0; j_background_node < Background::n_nodes_;
          j_background_node++)
        for (unsigned int j_dir = 0; j_dir < 3; j_dir++)
        {
          auto [d_pk1_j_background, _] = evaluate_variation_first_pk_at_node_dir(
              j_background_node, j_dir, quantities_at_xi_background, element2_kinem_);
          Core::LinAlg::Matrix<3, 1> traction_d_pk1_j_background(
              Core::LinAlg::Initialization::zero);
          traction_d_pk1_j_background.multiply(d_pk1_j_background, unit_normal_interface);

          for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
          {
            local_stress_parent_background(nodes_interface_locations[i_interface_node] * 3 + i_dir,
                j_background_node * 3 + j_dir) -=
                N_interface(i_interface_node) * traction_d_pk1_j_background(i_dir) *
                (1.0 - params_.nitsche_average_weight_param_) * weight * determinant_interface;
          }
        }

    // Terms in \delta \Pi_{Nitsche}^{background} , displacement_{background}
    Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double>
        d_pk1_background_disp_background(Core::LinAlg::Initialization::zero);

    for (unsigned int i_background_node = 0; i_background_node < Background::n_nodes_;
        i_background_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [d_pk1_i_background, _] = evaluate_variation_first_pk_at_node_dir(
            i_background_node, i_dir, quantities_at_xi_background, element2_kinem_);

        Core::LinAlg::Matrix<3, 1> traction_i_background(Core::LinAlg::Initialization::zero);
        traction_i_background.multiply(d_pk1_i_background, unit_normal_interface);

        for (unsigned int j_background_node = 0; j_background_node < Background::n_nodes_;
            j_background_node++)
        {
          for (unsigned int j_dir = 0; j_dir < 3; j_dir++)
          {
            d_pk1_background_disp_background(
                i_background_node * 3 + i_dir, j_background_node * 3 + j_dir) +=
                traction_i_background(j_dir) * N_background(j_background_node) *
                (1.0 - params_.nitsche_average_weight_param_) * weight * determinant_interface;
          }
        }
      }
    local_stress_background.update(1.0, d_pk1_background_disp_background, 1.0);
    local_stress_background.update_t(1.0, d_pk1_background_disp_background, 1.0);

    for (unsigned int i_background_node = 0; i_background_node < Background::n_nodes_;
        i_background_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [_, lin_dependencies_i_background] = evaluate_variation_first_pk_at_node_dir(
            i_background_node, i_dir, quantities_at_xi_background, element2_kinem_);

        for (unsigned int j_background_node = 0; j_background_node < Background::n_nodes_;
            j_background_node++)
        {
          for (unsigned int j_dir = 0; j_dir < 3; j_dir++)
          {
            auto [_, lin_dependencies_j_background] = evaluate_variation_first_pk_at_node_dir(
                j_background_node, j_dir, quantities_at_xi_background, element2_kinem_);

            auto lin_d_pk1 = evaluate_lin_variation_first_pk(lin_dependencies_i_background,
                lin_dependencies_j_background, quantities_at_xi_background);
            Core::LinAlg::Matrix<3, 1> traction_lin_d_pk1(Core::LinAlg::Initialization::zero);
            traction_lin_d_pk1.multiply(lin_d_pk1, unit_normal_interface);

            local_stress_background(i_background_node * 3 + i_dir, j_background_node * 3 + j_dir) -=
                (traction_lin_d_pk1(0) * gap_at_xi(0) + traction_lin_d_pk1(1) * gap_at_xi(1) +
                    traction_lin_d_pk1(2) * gap_at_xi(2)) *
                (1.0 - params_.nitsche_average_weight_param_) * weight * determinant_interface;
          }
        }
      }

    // Obtain the contributions to the local constraint
    for (unsigned int i_parent_node = 0; i_parent_node < ParentInterface::n_nodes_; i_parent_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [d_pk1_i_parent, _] = evaluate_variation_first_pk_at_node_dir(
            i_parent_node, i_dir, quantities_at_xi_parent, parent_element1_kinem_);

        Core::LinAlg::Matrix<3, 1> d_traction_i_parent(Core::LinAlg::Initialization::zero);
        d_traction_i_parent.multiply(d_pk1_i_parent, unit_normal_interface);

        local_constraint_stress(i_parent_node * 3 + i_dir) -=
            (d_traction_i_parent(0) * gap_at_xi(0) + d_traction_i_parent(1) * gap_at_xi(1) +
                d_traction_i_parent(2) * gap_at_xi(2)) *
            params_.nitsche_average_weight_param_ * weight * determinant_interface;
      }

    for (unsigned int i_background_node = 0; i_background_node < Background::n_nodes_;
        i_background_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        auto [d_pk1_i_background, _] = evaluate_variation_first_pk_at_node_dir(
            i_background_node, i_dir, quantities_at_xi_background, element2_kinem_);

        Core::LinAlg::Matrix<3, 1> d_traction_i_background(Core::LinAlg::Initialization::zero);
        d_traction_i_background.multiply(d_pk1_i_background, unit_normal_interface);

        local_constraint_stress(ParentInterface::n_dof_ + i_background_node * 3 + i_dir) -=
            (d_traction_i_background(0) * gap_at_xi(0) + d_traction_i_background(1) * gap_at_xi(1) +
                d_traction_i_background(2) * gap_at_xi(2)) *
            (1.0 - params_.nitsche_average_weight_param_) * weight * determinant_interface;
      }

    for (unsigned int i_interface_node = 0; i_interface_node < Interface::n_nodes_;
        i_interface_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        local_constraint_stress(nodes_interface_locations[i_interface_node] * 3 + i_dir) -=
            traction_pk1_weighted(i_dir) * N_interface(i_interface_node) * weight *
            determinant_interface;
      }

    for (unsigned int i_background_node = 0; i_background_node < Background::n_nodes_;
        i_background_node++)
      for (unsigned int i_dir = 0; i_dir < 3; i_dir++)
      {
        local_constraint_stress(ParentInterface::n_dof_ + i_background_node * 3 + i_dir) +=
            traction_pk1_weighted(i_dir) * N_background(i_background_node) * weight *
            determinant_interface;
      }
  }
}

template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::evaluate_penalty_contributions_nitsche(Core::LinAlg::Matrix<Interface::n_dof_,
                                                            Interface::n_dof_, double>&
                                                            local_penalty_interface,
    Core::LinAlg::Matrix<Background::n_dof_, Background::n_dof_, double>& local_penalty_background,
    Core::LinAlg::Matrix<Interface::n_dof_, Background::n_dof_, double>&
        local_penalty_interface_background,
    Core::LinAlg::Matrix<Interface::n_dof_ + Background::n_dof_, 1, double>&
        local_constraint_penalty)
{
  // Initialize the local penalty matrices.
  local_penalty_interface.put_scalar(0.0);
  local_penalty_background.put_scalar(0.0);
  local_penalty_interface_background.put_scalar(0.0);
  local_constraint_penalty.put_scalar(0.0);

  // Initialize variables for shape function values.
  Core::LinAlg::Matrix<1, Interface::n_nodes_ * Interface::n_val_, double> N_interface(
      Core::LinAlg::Initialization::zero);
  Core::LinAlg::Matrix<1, Background::n_nodes_ * Background::n_val_, double> N_background(
      Core::LinAlg::Initialization::zero);

  // Calculate the penalty matrices.
  // Gauss point loop
  for (size_t it_gp = 0; it_gp < interface_integration_points_.size(); it_gp++)
  {
    auto& [xi_interface, xi_background, weight] = interface_integration_points_[it_gp];

    double determinant_interface = Constraints::EmbeddedMesh::get_determinant_interface_element(
        xi_interface, this->element_1());

    // Get the shape function matrices
    N_interface.clear();
    N_background.clear();

    GeometryPair::EvaluateShapeFunction<Interface>::evaluate(
        N_interface, xi_interface, ele1pos_.shape_function_data_);
    GeometryPair::EvaluateShapeFunction<Background>::evaluate(
        N_background, xi_background, ele2pos_.shape_function_data_);

    // Fill in the local penalty matrix K_penalty_interface.
    for (unsigned int i_interface_node = 0; i_interface_node < Interface::n_nodes_;
        i_interface_node++)
      for (unsigned int i_interface_val = 0; i_interface_val < Interface::n_val_; i_interface_val++)
        for (unsigned int j_interface_node = 0; j_interface_node < Interface::n_nodes_;
            j_interface_node++)
          for (unsigned int j_interface_val = 0; j_interface_val < Interface::n_val_;
              j_interface_val++)
            for (unsigned int i_dim = 0; i_dim < 3; i_dim++)
              local_penalty_interface(
                  i_interface_node * Interface::n_val_ * 3 + i_interface_val * 3 + i_dim,
                  j_interface_node * Interface::n_val_ * 3 + j_interface_val * 3 + i_dim) +=
                  N_interface(i_interface_node * Interface::n_val_ + i_interface_val) *
                  N_interface(j_interface_node * Interface::n_val_ + j_interface_val) * weight *
                  determinant_interface;

    // Fill in the local penalty matrix K_penalty_background.
    for (unsigned int i_solid_node = 0; i_solid_node < Background::n_nodes_; i_solid_node++)
      for (unsigned int i_solid_val = 0; i_solid_val < Background::n_val_; i_solid_val++)
        for (unsigned int j_solid_node = 0; j_solid_node < Background::n_nodes_; j_solid_node++)
          for (unsigned int j_solid_val = 0; j_solid_val < Background::n_val_; j_solid_val++)
            for (unsigned int i_dim = 0; i_dim < 3; i_dim++)
              local_penalty_background(
                  i_solid_node * Background::n_val_ * 3 + i_solid_val * 3 + i_dim,
                  j_solid_node * Background::n_val_ * 3 + j_solid_val * 3 + i_dim) +=
                  N_background(i_solid_node * Background::n_val_ + i_solid_val) *
                  N_background(j_solid_node * Background::n_val_ + j_solid_val) * weight *
                  determinant_interface;

    // Fill in the local penalty matrix K_penalty_interface_background.
    for (unsigned int i_interface_node = 0; i_interface_node < Interface::n_nodes_;
        i_interface_node++)
      for (unsigned int i_interface_val = 0; i_interface_val < Interface::n_val_; i_interface_val++)
        for (unsigned int i_solid_node = 0; i_solid_node < Background::n_nodes_; i_solid_node++)
          for (unsigned int i_solid_val = 0; i_solid_val < Background::n_val_; i_solid_val++)
            for (unsigned int i_dim = 0; i_dim < 3; i_dim++)
              local_penalty_interface_background(
                  i_interface_node * Interface::n_val_ * 3 + i_interface_val * 3 + i_dim,
                  i_solid_node * Background::n_val_ * 3 + i_solid_val * 3 + i_dim) +=
                  N_interface(i_interface_node * Interface::n_val_ + i_interface_val) *
                  N_background(i_solid_node * Background::n_val_ + i_solid_val) * weight *
                  determinant_interface;
  }

  // Add the local constraint contributions.
  for (unsigned int i_interface = 0; i_interface < Interface::n_dof_; i_interface++)
  {
    for (unsigned int j_interface = 0; j_interface < Interface::n_dof_; j_interface++)
      local_constraint_penalty(i_interface) += local_penalty_interface(i_interface, j_interface) *
                                               this->ele1dis_.element_position_(j_interface);
    for (unsigned int i_background = 0; i_background < Background::n_dof_; i_background++)
      local_constraint_penalty(i_interface) -=
          local_penalty_interface_background(i_interface, i_background) *
          this->ele2dis_.element_position_(i_background);
  }

  for (unsigned int i_background = 0; i_background < Background::n_dof_; i_background++)
  {
    for (unsigned int j_background = 0; j_background < Background::n_dof_; j_background++)
      local_constraint_penalty(Interface::n_dof_ + i_background) +=
          local_penalty_background(i_background, j_background) *
          this->ele2dis_.element_position_(j_background);
    for (unsigned int i_interface = 0; i_interface < Interface::n_dof_; i_interface++)
      local_constraint_penalty(Interface::n_dof_ + i_background) -=
          local_penalty_interface_background(i_interface, i_background) *
          this->ele1dis_.element_position_(i_interface);
  }
}

template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::
    get_projected_gauss_rule_on_interface_and_background_ele_for_visualization(
        Core::IO::VisualizationData& background_integration_points_visualization_data,
        Core::IO::VisualizationData& interface_integration_points_visualization_data)
{
  Constraints::EmbeddedMesh::
      get_projected_gauss_rule_on_interface_and_background_ele_for_visualization<Interface,
          Background>(element_1(), element_2(), ele1pos_, ele2pos_,
          background_integration_points_visualization_data,
          interface_integration_points_visualization_data, interface_integration_points_,
          num_gauss_points_boundary_cell_);
}

template <typename Interface, typename ParentInterface, typename Background>
void Constraints::EmbeddedMesh::SurfaceToBackgroundCouplingPairNitsche<Interface, ParentInterface,
    Background>::get_gauss_rule_in_cut_element_for_visualization(Core::IO::VisualizationData&
        cut_element_integration_points_visualization_data)
{
  Constraints::EmbeddedMesh::get_gauss_rule_in_cut_element_for_visualization<Background>(
      element_2(), this->ele2pos_, *get_cutwizard(),
      cut_element_integration_points_visualization_data);
}

/**
 * Explicit template initialization of template class.
 */
namespace Constraints::EmbeddedMesh
{
  using namespace GeometryPair;

  template class SurfaceToBackgroundCouplingPairNitsche<t_quad4, t_hex8, t_hex8>;
  template class SurfaceToBackgroundCouplingPairNitsche<t_nurbs9, t_nurbs27, t_hex8>;
  template class SurfaceToBackgroundCouplingPairNitsche<t_nurbs9, t_nurbs27, t_wedge6>;

}  // namespace Constraints::EmbeddedMesh

FOUR_C_NAMESPACE_CLOSE
