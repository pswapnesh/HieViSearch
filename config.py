"""
Configuration file for HieVi models and their download URLs.
"""

import json
import os

def get_model_config(model_name):
    """Get configuration for a specific model."""
    config_path = os.path.join(os.path.dirname(__file__), 'config.json')
    with open(config_path, 'r') as f:
        model_configs = json.load(f)
    
    if model_name not in model_configs:
        raise ValueError(f"Unknown model: {model_name}. Available models: {list(model_configs.keys())}")
    return model_configs[model_name]