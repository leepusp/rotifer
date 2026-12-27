__doc__ = '''
Rapid Open-source Tools and Infrastructure For data Exploration and Research
============================================================================

Rotifer is a multi-language collection of high-level programming libraries
for the development of data analysis pipelines, mostly targeting problems in
comparative genomics and the computational analysis of biological sequences.

It also provides a collection of easy to use command line tools based on this framework.
'''

# Import modules
import os
import sys
import tempfile
import logging as logging
from rotifer.core import logger as rcl

def _setup_config(logger):
    from rotifer.core import config as CoreConfig
    from rotifer.core import _writable
    from rotifer.core.functions import loadConfig

    # Reset configuration using environment variables
    config = loadConfig(":" + __name__, defaults = {
        'data': os.environ['ROTIFER_DATA'] if 'ROTIFER_DATA' in os.environ else "/databases",
        **CoreConfig
    })

    # The cache must be a directory that exists: importing creates nothing
    cache = os.environ.get('ROTIFER_CACHE') or config.get('cache')
    config['cache'] = os.path.expanduser(cache or '/tmp')
    if not (os.path.isdir(config['cache']) and _writable(config['cache'])):
        fallback = tempfile.gettempdir()
        if cache:
            logger.warning(f"Cache directory {config['cache']} does not exist or is not writable, using {fallback}")
        config['cache'] = fallback

    # Return main configuration
    return config

# Setup configuration
logger = rcl.get_logger(__name__)
config = _setup_config(logger)
GlobalConfig = config
