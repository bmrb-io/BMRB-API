# Configuration file for the Sphinx documentation builder.
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import os
import sys

# The local extension that renders the MCP tool reference from mcp/tools.json
sys.path.insert(0, os.path.join(os.path.abspath('.'), '_ext'))

# -- Project information -----------------------------------------------------

project = 'BMRB API'
copyright = 'UConn Health'
author = 'BMRB'
release = 'v2'

# -- General configuration ---------------------------------------------------

extensions = [
    'myst_parser',
    'sphinx_copybutton',
    'mcp_tools',
]

source_suffix = {'.md': 'markdown', '.rst': 'restructuredtext'}

myst_enable_extensions = ['colon_fence', 'deflist']
# Give headings down to ### anchors, so that pages can link to #some-heading
myst_heading_anchors = 3

templates_path = ['_templates']

# Keep straight quotes: the docs quote JSON values and identifiers
smartquotes = False
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'README.md']

# Don't copy the "$ " or ">>> " prompts
copybutton_prompt_text = r'\$ |>>> '
copybutton_prompt_is_regexp = True

# -- Options for HTML output -------------------------------------------------

html_theme = 'furo'
html_title = 'BMRB API'
html_static_path = ['_static']
html_css_files = ['custom.css']
html_theme_options = {
    'source_repository': 'https://github.com/bmrb-io/BMRB-API/',
    'source_branch': 'master',
    'source_directory': 'docs/',
}
