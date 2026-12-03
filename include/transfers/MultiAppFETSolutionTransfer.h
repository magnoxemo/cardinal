#pragma once

#include "MultiAppGeneralFieldTransfer.h"
#include "CardinalEnums.h"
#include "libmesh/point_locator_base.h"

class FETMeshTally;
class FETSurfaceTally;

/**
 * Transfers a functional expansion tally to the nodes of a target (sub)app mesh by evaluating the
 * expansion at the target points, instead of transferring an auxvariable. The point collection,
 * bounding box checks and parallel communication come from MultiAppGeneralFieldTransfer; only the
 * evaluation of the source is specialised. The expansion itself, its standard deviation or its
 * relative error can be transferred.
 */
class MultiAppFETSolutionTransfer : public MultiAppGeneralFieldTransfer
{
public:
  static InputParameters validParams();

  MultiAppFETSolutionTransfer(const InputParameters & parameters);

protected:
  virtual void prepareEvaluationOfInterpValues(const unsigned int var_index) override;

  virtual void
  evaluateInterpValues(const unsigned int var_index,
                       const std::vector<std::pair<Point, unsigned int>> & incoming_points,
                       std::vector<std::pair<Real, Real>> & outgoing_vals) override;

  virtual std::string getDataSourceName(unsigned int var_index) const override;

private:
  /// Evaluate the tally of source problem i_from at a point in that app's frame
  Real evaluateTally(const unsigned int i_from, const Point & p) const;

  /// Evaluate the requested quantity of a tally on an element (mesh) or facet (surface)
  template <typename Tally, typename Location>
  Real evaluate(const Tally & tally, const Location location, const Point & p) const;

  /**
   * Index of the surface tally facet closest to a point, or -1 if no facet is within
   * 'surface_distance_tolerance'. On success, p_facet is the closest point on that facet.
   */
  int closestFacet(const unsigned int i_from, const Point & p, Point & p_facet) const;

  /// Name of the FET tally object in the OpenMCCellAverageProblem
  const std::string _tally_name;
  /// Name of the score to transfer
  const std::string _score;
  /// External filter bin (0 if the tally has no external filters)
  const unsigned int _ext_bin;
  /// Which quantity to transfer
  const statistics::OutputEnum _output;
  /// Maximum distance between a target point and a tallied surface
  const Real _surface_tol;
  /// Index of the score within the tally; resolved when preparing the evaluation
  unsigned int _local_score = 0;

  std::vector<libMesh::BoundingBox> _local_bboxes;
  std::vector<std::unique_ptr<libMesh::PointLocatorBase>> _point_locators;
  /// Tally per source problem (only one of each pair is set)
  std::vector<const FETMeshTally *> _mesh_tallies;
  std::vector<const FETSurfaceTally *> _surface_tallies;
};
