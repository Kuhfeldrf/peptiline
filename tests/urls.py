"""URL config for view-level tests: the three analysis modules only.

peptiline.urls also mounts the admin site, which would pull auth, messages
and admin into the minimal test settings in conftest.py.
"""
from django.urls import include, path

urlpatterns = [
    path("data_transformation/", include("data_transformation.urls")),
    path("data_analysis/", include("data_analysis.urls", namespace="data_analysis")),
    path("heatmap/", include("heatmap_viz.urls", namespace="heatmap_viz")),
]
